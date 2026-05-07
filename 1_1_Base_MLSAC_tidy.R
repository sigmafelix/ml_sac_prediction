source("1_Base_MLSAC.r")

if (requireNamespace("pacman", quietly = TRUE)) {
  pacman::p_load(tidymodels, spatialsample, finetune)
} else {
  library(tidymodels)
  library(spatialsample)
  library(finetune)
}

.mlsac_metric_vector <- function(truth, estimate) {
  truth <- as.numeric(truth)
  estimate <- as.numeric(estimate)
  ok <- is.finite(truth) & is.finite(estimate)
  truth <- truth[ok]
  estimate <- estimate[ok]

  if (length(truth) == 0) {
    return(c(RMSE = NA_real_, MAE = NA_real_, MAPE = NA_real_, expvar = NA_real_, spearmanrho = NA_real_))
  }

  rmse_val <- sqrt(mean((truth - estimate)^2, na.rm = TRUE))
  mae_val <- mean(abs(truth - estimate), na.rm = TRUE)

  denom <- ifelse(abs(truth) < .Machine$double.eps, NA_real_, truth)
  mape_val <- mean(abs((truth - estimate) / denom), na.rm = TRUE)

  res <- truth - estimate
  vtruth <- stats::var(truth, na.rm = TRUE)
  expvar_val <- if (is.na(vtruth) || vtruth <= .Machine$double.eps) NA_real_ else 1 - (stats::var(res, na.rm = TRUE) / vtruth)
  spear_val <- suppressWarnings(stats::cor(truth, estimate, method = "spearman", use = "pairwise.complete.obs"))

  c(RMSE = rmse_val, MAE = mae_val, MAPE = mape_val, expvar = expvar_val, spearmanrho = spear_val)
}

.mlsac_best_predictions <- function(tuned_object, best_params) {
  preds <- tune::collect_predictions(tuned_object)
  if (nrow(preds) == 0 || nrow(best_params) == 0) {
    return(preds)
  }

  by_cols <- intersect(colnames(best_params), colnames(preds))
  if (length(by_cols) == 0) {
    return(preds)
  }

  preds <- dplyr::semi_join(preds, best_params, by = by_cols)
  preds
}

.mlsac_spatial_cv <- function(input_sf, ncv) {
  tryCatch(
    spatialsample::spatial_clustering_cv(input_sf, v = ncv),
    error = function(e) rsample::vfold_cv(sf::st_set_geometry(input_sf, NULL), v = ncv)
  )
}

.mlsac_varimp <- function(final_fit, alg_name, xvec) {
  out <- data.frame(independent = xvec, res = rep(NA_real_, length(xvec)), stringsAsFactors = FALSE)

  if (grepl("ranger|RRF", alg_name)) {
    rf_fit <- tryCatch(workflows::extract_fit_engine(final_fit), error = function(e) NULL)
    if (!is.null(rf_fit) && !is.null(rf_fit$importance)) {
      imp <- rf_fit$importance
      if (is.matrix(imp)) {
        imp <- imp[, 1]
      }
      imp <- as.numeric(imp)
      names(imp) <- rownames(rf_fit$importance)
      out$res <- imp[out$independent]
      return(out)
    }
  }

  if (grepl("lm", alg_name)) {
    lm_fit <- tryCatch(workflows::extract_fit_engine(final_fit), error = function(e) NULL)
    if (!is.null(lm_fit)) {
      cf <- stats::coef(lm_fit)
      cf <- cf[names(cf) != "(Intercept)"]
      out$res <- abs(as.numeric(cf[out$independent]))
      return(out)
    }
  }

  out
}

.mlsac_fit_single <- function(input_data, alg_name, yvec, xvec, std, ncv, seed.num) {
  set.seed(seed.num)

  input_sf <- input_data %>% dplyr::select(dplyr::all_of(c(yvec, xvec)))
  input_df <- sf::st_set_geometry(input_sf, NULL)

  if (std) {
    input_df <- input_df %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ as.vector(scale(.))))
    input_sf <- input_sf %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ as.vector(scale(.))))
  }

  form <- stats::as.formula(paste(yvec, "~", paste(xvec, collapse = " + ")))
  rsmp <- .mlsac_spatial_cv(input_sf, ncv = ncv)

  ctrl_grid <- tune::control_grid(save_pred = TRUE, verbose = FALSE)
  ctrl_race <- finetune::control_race(save_pred = TRUE, verbose_elim = FALSE)

  model_id <- stringr::str_remove(alg_name, "^regr\\.")

  if (grepl("^lm$", model_id)) {
    wf <- workflows::workflow() %>%
      workflows::add_formula(form) %>%
      workflows::add_model(parsnip::linear_reg() %>% parsnip::set_engine("lm") %>% parsnip::set_mode("regression"))

    cv_fit <- tune::fit_resamples(
      wf,
      resamples = rsmp,
      metrics = yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::mape),
      control = tune::control_resamples(save_pred = TRUE)
    )

    preds <- tune::collect_predictions(cv_fit)
    mvec <- .mlsac_metric_vector(preds[[yvec]], preds$.pred)

    final_fit <- parsnip::fit(wf, data = input_df)
    pred_all <- predict(final_fit, new_data = input_df)$.pred
    residuals <- as.numeric(input_df[[yvec]] - pred_all)

    return(list(
      tuneResult = list(
        y = mvec,
        best.params = tibble::tibble(),
        grid.search = cv_fit,
        anova.race = NULL
      ),
      y = as.numeric(input_df[[yvec]]),
      residuals = residuals,
      varimp = .mlsac_varimp(final_fit, alg_name, xvec)
    ))
  }

  if (grepl("nnet|brnn", model_id)) {
    n <- nrow(input_df)
    size_upper <- ifelse(floor(n / 30) <= 3, 10, min(floor(n / 30), 16))
    size_upper <- max(2, size_upper)

    wf <- workflows::workflow() %>%
      workflows::add_formula(form) %>%
      workflows::add_model(
        parsnip::mlp(hidden_units = tune::tune("size"), penalty = 0, epochs = 100) %>%
          parsnip::set_engine("nnet", trace = FALSE) %>%
          parsnip::set_mode("regression")
      )

    grid <- tidyr::expand_grid(size = seq.int(2, size_upper, by = 1))

    grid_fit <- tune::tune_grid(
      wf,
      resamples = rsmp,
      grid = grid,
      metrics = yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::mape),
      control = ctrl_grid
    )

    race_fit <- tryCatch(
      finetune::tune_race_anova(
        wf,
        resamples = rsmp,
        grid = grid,
        metrics = yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::mape),
        control = ctrl_race
      ),
      error = function(e) NULL
    )

    best_tbl <- if (!is.null(race_fit)) tune::select_best(race_fit, metric = "rmse") else tune::select_best(grid_fit, metric = "rmse")
    chosen <- if (!is.null(race_fit)) race_fit else grid_fit

    preds <- .mlsac_best_predictions(chosen, best_tbl)
    mvec <- .mlsac_metric_vector(preds[[yvec]], preds$.pred)

    final_wf <- tune::finalize_workflow(wf, best_tbl)
    final_fit <- parsnip::fit(final_wf, data = input_df)
    pred_all <- predict(final_fit, new_data = input_df)$.pred
    residuals <- as.numeric(input_df[[yvec]] - pred_all)

    return(list(
      tuneResult = list(y = mvec, best.params = best_tbl, grid.search = grid_fit, anova.race = race_fit),
      y = as.numeric(input_df[[yvec]]),
      residuals = residuals,
      varimp = .mlsac_varimp(final_fit, alg_name, xvec)
    ))
  }

  if (grepl("ranger|RRF", model_id)) {
    p <- length(xvec)
    n <- nrow(input_df)
    mtry_low <- max(1, floor(p / 2))
    mtry_high <- max(mtry_low, floor(p))
    maxnodes_low <- max(2, floor(n / 5))
    maxnodes_high <- max(maxnodes_low, min(floor(n * 0.75), 1000))

    wf <- workflows::workflow() %>%
      workflows::add_formula(form) %>%
      workflows::add_model(
        parsnip::rand_forest(mtry = tune::tune("mtry"), trees = 500) %>%
          parsnip::set_engine("ranger", maxnodes = tune::tune("maxnodes"), importance = TRUE) %>%
          parsnip::set_mode("regression")
      )

    grid <- tidyr::expand_grid(
      mtry = seq.int(mtry_low, mtry_high, by = 1),
      maxnodes = seq.int(maxnodes_low, maxnodes_high, by = 1)
    )

    grid_fit <- tune::tune_grid(
      wf,
      resamples = rsmp,
      grid = grid,
      metrics = yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::mape),
      control = ctrl_grid
    )

    race_fit <- tryCatch(
      finetune::tune_race_anova(
        wf,
        resamples = rsmp,
        grid = grid,
        metrics = yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::mape),
        control = ctrl_race
      ),
      error = function(e) NULL
    )

    best_tbl <- if (!is.null(race_fit)) tune::select_best(race_fit, metric = "rmse") else tune::select_best(grid_fit, metric = "rmse")
    chosen <- if (!is.null(race_fit)) race_fit else grid_fit

    preds <- .mlsac_best_predictions(chosen, best_tbl)
    mvec <- .mlsac_metric_vector(preds[[yvec]], preds$.pred)

    final_wf <- tune::finalize_workflow(wf, best_tbl)
    final_fit <- parsnip::fit(final_wf, data = input_df)
    pred_all <- predict(final_fit, new_data = input_df)$.pred
    residuals <- as.numeric(input_df[[yvec]] - pred_all)

    return(list(
      tuneResult = list(y = mvec, best.params = best_tbl, grid.search = grid_fit, anova.race = race_fit),
      y = as.numeric(input_df[[yvec]]),
      residuals = residuals,
      varimp = .mlsac_varimp(final_fit, alg_name, xvec)
    ))
  }

  if (grepl("svm|SVR", model_id)) {
    nu_vals <- 10^(-4:4)
    gamma_vals <- 2^(-6:6)
    degree_vals <- 2:4

    svm_defs <- list(
      linear = list(
        wf = workflows::workflow() %>%
          workflows::add_formula(form) %>%
          workflows::add_model(
            parsnip::svm_linear(cost = tune::tune("nu")) %>%
              parsnip::set_engine("kernlab") %>%
              parsnip::set_mode("regression")
          ),
        grid = tidyr::expand_grid(nu = nu_vals)
      ),
      radial = list(
        wf = workflows::workflow() %>%
          workflows::add_formula(form) %>%
          workflows::add_model(
            parsnip::svm_rbf(cost = tune::tune("nu"), rbf_sigma = tune::tune("gamma")) %>%
              parsnip::set_engine("kernlab") %>%
              parsnip::set_mode("regression")
          ),
        grid = tidyr::expand_grid(nu = nu_vals, gamma = gamma_vals)
      ),
      polynomial = list(
        wf = workflows::workflow() %>%
          workflows::add_formula(form) %>%
          workflows::add_model(
            parsnip::svm_poly(cost = tune::tune("nu"), degree = tune::tune("degree"), scale_factor = 1) %>%
              parsnip::set_engine("kernlab") %>%
              parsnip::set_mode("regression")
          ),
        grid = tidyr::expand_grid(nu = nu_vals, degree = degree_vals)
      )
    )

    tuned <- lapply(names(svm_defs), function(k) {
      def <- svm_defs[[k]]
      gfit <- tune::tune_grid(
        def$wf,
        resamples = rsmp,
        grid = def$grid,
        metrics = yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::mape),
        control = ctrl_grid
      )
      rfit <- tryCatch(
        finetune::tune_race_anova(
          def$wf,
          resamples = rsmp,
          grid = def$grid,
          metrics = yardstick::metric_set(yardstick::rmse, yardstick::mae, yardstick::mape),
          control = ctrl_race
        ),
        error = function(e) NULL
      )
      best_tbl <- if (!is.null(rfit)) tune::select_best(rfit, metric = "rmse") else tune::select_best(gfit, metric = "rmse")
      chosen <- if (!is.null(rfit)) rfit else gfit
      pred_best <- .mlsac_best_predictions(chosen, best_tbl)
      mvec <- .mlsac_metric_vector(pred_best[[yvec]], pred_best$.pred)
      list(kernel = k, wf = def$wf, grid = gfit, race = rfit, best = best_tbl, metric = mvec)
    })

    rmse_vec <- vapply(tuned, function(z) z$metric[["RMSE"]], numeric(1))
    best_i <- which.min(rmse_vec)
    best_run <- tuned[[best_i]]

    best_params <- dplyr::mutate(best_run$best, kernel = best_run$kernel)
    final_wf <- tune::finalize_workflow(best_run$wf, best_run$best)
    final_fit <- parsnip::fit(final_wf, data = input_df)
    pred_all <- predict(final_fit, new_data = input_df)$.pred
    residuals <- as.numeric(input_df[[yvec]] - pred_all)

    return(list(
      tuneResult = list(
        y = best_run$metric,
        best.params = best_params,
        grid.search = lapply(tuned, `[[`, "grid"),
        anova.race = lapply(tuned, `[[`, "race")
      ),
      y = as.numeric(input_df[[yvec]]),
      residuals = residuals,
      varimp = .mlsac_varimp(final_fit, alg_name, xvec)
    ))
  }

  warning(paste("Unsupported algorithm:", alg_name))
  list(
    tuneResult = list(y = c(RMSE = NA_real_, MAE = NA_real_, MAPE = NA_real_, expvar = NA_real_, spearmanrho = NA_real_),
                      best.params = tibble::tibble(),
                      grid.search = NULL,
                      anova.race = NULL),
    y = as.numeric(input_df[[yvec]]),
    residuals = rep(NA_real_, nrow(input_df)),
    varimp = data.frame(independent = xvec, res = rep(NA_real_, length(xvec)), stringsAsFactors = FALSE)
  )
}

.mlsac_run <- function(input_data, algs, yvec, xvec, std, ncv, seed.num, ncore, include_y = FALSE) {
  if (length(yvec) != 1) {
    stop("The task cannot run with yvec longer than 1.")
  }

  cl <- parallel::makeCluster(max(1, ncore))
  doParallel::registerDoParallel(cl)
  on.exit({
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
  }, add = TRUE)

  results <- algs %>% split(., .) %>% lapply(function(a) {
    fit <- .mlsac_fit_single(input_data, a, yvec, xvec, std, ncv, seed.num)
    if (!include_y) {
      fit$y <- NULL
    }
    fit
  })

  results
}

mlr_learn <- function(input_data, algs = list(), yvec, xvec,
                      cvmethod = "CV", ncore = parallel::detectCores() - 2,
                      std = FALSE, ncv = 10, seed.num = 202006) {
  .mlsac_run(
    input_data = input_data,
    algs = algs,
    yvec = yvec,
    xvec = xvec,
    std = std,
    ncv = ncv,
    seed.num = seed.num,
    ncore = ncore,
    include_y = FALSE
  )
}

mlr_learn_tr <- function(input_data, algs = list(), yvec, xvec,
                         ncore = parallel::detectCores() - 2, std = FALSE, ncv = 10,
                         seed.num = 202006) {
  .mlsac_run(
    input_data = input_data,
    algs = algs,
    yvec = yvec,
    xvec = xvec,
    std = std,
    ncv = ncv,
    seed.num = seed.num,
    ncore = ncore,
    include_y = TRUE
  )
}

extr_modelres <- function(mm, yvec, modellist = calg1, neighbor, mode = 1) {
  model_pat <- "(lm|nnet|ranger|RRF|svm|SVR|brnn)"

  parse_model <- function(x) {
    m <- stringr::str_extract(x, model_pat)
    ifelse(is.na(m), x, m)
  }

  parse_yvar <- function(x) {
    y <- stringr::str_remove(x, paste0(".regr.", model_pat, ".*"))
    y <- stringr::str_remove(y, paste0(".", model_pat, ".*"))
    y
  }

  lw <- spdep::nb2listw(neighbor, zero.policy = TRUE)

  if (mode != 1) {
    mm.vals <- mm %>%
      lapply(function(x) {
        x %>%
          lapply(function(y) {
            yv <- y$tuneResult$y
            ym <- spdep::moran.test(x = y$residuals, listw = lw, zero.policy = TRUE)$estimate[1]
            c(yv[1:3], ym)
          }) %>%
          do.call(c, .) %>%
          data.frame(measure = c("RMSE", "MAE", "MAPE", "res.MI"), value = .)
      }) %>%
      do.call(rbind, .) %>%
      cbind(Model = rownames(.), .) %>%
      dplyr::mutate(
        YVAR = parse_yvar(Model),
        Model = parse_model(Model)
      )
  } else {
    mm.vals <- mm %>%
      lapply(function(x) {
        x %>%
          lapply(function(y) {
            yt <- y$y
            ye <- y$y - y$residuals
            ymi <- spdep::moran.test(ye, lw, zero.policy = TRUE)$estimate[1]
            ym <- c(
              RMSE = sqrt(mean((yt - ye)^2, na.rm = TRUE)),
              NRMSE = sqrt(mean((yt - ye)^2, na.rm = TRUE)) / (max(yt, na.rm = TRUE) - min(yt, na.rm = TRUE)),
              MAE = mean(abs(yt - ye), na.rm = TRUE),
              MAPE = mean(abs((yt - ye) / ifelse(abs(yt) < .Machine$double.eps, NA_real_, yt)), na.rm = TRUE),
              res.MI = ymi
            )
            ym
          }) %>%
          do.call(c, .) %>%
          data.frame(measure = c("RMSE", "NRMSE", "MAE", "MAPE", "res.MI"), value = .)
      }) %>%
      do.call(rbind, .) %>%
      cbind(Model = rownames(.), .) %>%
      dplyr::mutate(
        YVAR = parse_yvar(Model),
        Model = parse_model(Model)
      )
  }

  mm.vals
}

posthoc_mi <- function(mi, sfd, yvec, xvec) {
  sfd <- sfd %>%
    dplyr::mutate(dplyr::across(where(is.numeric), ~ as.vector(scale(.))))

  sfd.nw <- spdep::nb2listw(
    spdep::knearneigh(
      sfd,
      ifelse(floor(0.1 * nrow(sfd)) < 30, 30, floor(0.1 * nrow(sfd))
      )
    ) %>%
      spdep::knn2nb(),
    zero.policy = TRUE
  )

  yvec.mi <- lapply(yvec, function(y) {
    spdep::moran.test(sf::st_set_geometry(sfd[, y], NULL) %>% unlist(), listw = sfd.nw, zero.policy = TRUE)$estimate[1]
  })

  model_n <- if (length(mi) > 0) length(mi[[1]]) else 0

  res_result <- lapply(mi, function(x) {
    lapply(x, function(y) {
      val <- y[[1]]$y
      if (is.null(val) || length(val) < 3) return(NA_real_)
      as.numeric(val[3])
    }) %>%
      do.call(rbind, .) %>%
      data.frame() %>%
      cbind(rownames(.), .)
  }) %>%
    do.call(rbind, .)

  res_resid <- lapply(mi, function(x) {
    lapply(x, function(y) spdep::moran.test(y[[2]], sfd.nw, zero.policy = TRUE)$estimate[1]) %>%
      do.call(rbind, .) %>%
      data.frame() %>%
      cbind(rownames(.), .)
  }) %>%
    dplyr::bind_rows()

  extract_rank <- function(vimp, xvec_len) {
    if (is.null(vimp)) return(rep(NA_real_, xvec_len))
    if (is.data.frame(vimp) && "res" %in% colnames(vimp)) {
      vec <- vimp$res
      return(rank(vec, ties.method = "average", na.last = "keep"))
    }
    if (is.data.frame(vimp) && "Importance" %in% colnames(vimp)) {
      vec <- vimp$Importance
      return(rank(vec, ties.method = "average", na.last = "keep"))
    }
    if (is.list(vimp) && !is.null(vimp$res)) {
      return(rank(vimp$res, ties.method = "average", na.last = "keep"))
    }
    rep(NA_real_, xvec_len)
  }

  res_varimp <- lapply(mi, function(x) {
    lapply(x, function(y) extract_rank(y[[3]], length(xvec))) %>%
      do.call(rbind, .) %>%
      data.frame() %>%
      cbind(rownames(.), .)
  }) %>%
    do.call(rbind, .) %>%
    data.frame(stringsAsFactors = FALSE)

  colnames(res_varimp)[1] <- "Model"
  if (ncol(res_varimp) > 1) {
    max_col <- min(ncol(res_varimp), length(xvec) + 1)
    names(res_varimp)[2:max_col] <- xvec[seq_len(max_col - 1)]
  }

  res_varimp <- res_varimp %>%
    dplyr::mutate(dependent = rep(yvec, each = model_n)) %>%
    tidyr::pivot_longer(cols = all_of(xvec), names_to = "independent", values_to = "Rank")

  res_total <- cbind(res_result, res_resid) %>%
    dplyr::mutate(
      YVAR = rep(yvec, each = model_n),
      MoranI = rep(do.call(c, yvec.mi), each = model_n)
    ) %>%
    dplyr::select(-`rownames(.).1`)

  colnames(res_total) <- c("Model", "Rsquared.plain", "res.MI", "YVAR", "MoranI")

  res_sf <- sf_analysis(sfd, yvec, xvec, mode = "point", extract.coef = FALSE)
  res_sfc <- sf_analysis(sfd, yvec, xvec, mode = "point", extract.coef = TRUE)

  res_total <- dplyr::bind_rows(res_sf, res_total)
  res_varimp <- dplyr::bind_rows(res_sfc, res_varimp)

  list(res_total, res_varimp, res_sf, res_sfc)
}
