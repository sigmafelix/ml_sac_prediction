source("1_Base_MLSAC.r")

if (requireNamespace("pacman", quietly = TRUE)) {
  pacman::p_load(mlr3, mlr3learners, mlr3tuning, mlr3spatiotempcv)
} else {
  library(mlr3)
  library(mlr3learners)
  library(mlr3tuning)
  library(mlr3spatiotempcv)
}

.mlr3_metric_vector <- function(truth, estimate) {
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

.mlr3_spatial_cv <- function(task, ncv) {
  tryCatch(
    {
      mlr3spatiotempcv::rsmp("spcv_block", folds = ncv)$instantiate(task)
    },
    error = function(e) {
      mlr3::rsmp("cv", folds = ncv)$instantiate(task)
    }
  )
}

.mlr3_varimp <- function(learner_trained, alg_name, xvec) {
  out <- data.frame(independent = xvec, res = rep(NA_real_, length(xvec)), stringsAsFactors = FALSE)

  if (grepl("ranger|RRF", alg_name)) {
    return(tryCatch(
      {
        # ranger stores importance in $variable.importance
        imp <- learner_trained$model$variable.importance
        if (!is.null(imp) && length(imp) > 0) {
          # If matrix, take first column
          if (is.matrix(imp)) imp <- imp[, 1]
          imp <- as.numeric(imp)
          # Match importance values to xvec order
          matched_names <- intersect(names(imp), out$independent)
          out$res[out$independent %in% matched_names] <- imp[matched_names]
        }
        out
      },
      error = function(e) out
    ))
  }

  if (grepl("lm", alg_name)) {
    return(tryCatch(
      {
        cf <- stats::coef(learner_trained$model)
        if (!is.null(cf)) {
          cf <- cf[names(cf) != "(Intercept)"]
          matched_names <- intersect(names(cf), out$independent)
          out$res[out$independent %in% matched_names] <- abs(as.numeric(cf[matched_names]))
        }
        out
      },
      error = function(e) out
    ))
  }

  # For other algorithms (nnet, svm, brnn) return NA-filled dataframe
  out
}

.mlr3_fit_single <- function(input_data, alg_name, yvec, xvec, std, ncv, seed.num) {
  set.seed(seed.num)

  input_df <- input_data %>%
    sf::st_set_geometry(NULL) %>%
    dplyr::select(dplyr::all_of(c(yvec, xvec)))

  if (std) {
    input_df <- input_df %>%
      dplyr::mutate(dplyr::across(where(is.numeric), ~ as.vector(scale(.))))
  }

  model_id <- stringr::str_remove(alg_name, "^regr\\.")

  task <- tryCatch(
    mlr3::as_task_regr(input_df, target = yvec, id = "task"),
    error = function(e) {
      stop(paste("Failed to create task:", e$message))
    }
  )

  learner <- switch(
    model_id,
    "lm" = mlr3::lrn("regr.lm"),
    "nnet" = {
      lrn <- mlr3::lrn("regr.nnet", trace = FALSE)
      lrn$param_set$values <- list(size = 5, maxit = 100)
      lrn
    },
    "svm" = mlr3::lrn("regr.svm"),
    "ranger" = mlr3::lrn("regr.ranger", importance = "impurity"),
    "RRF" = mlr3::lrn("regr.ranger", importance = "impurity"),
    "brnn" = {
      lrn <- mlr3::lrn("regr.nnet", trace = FALSE)
      lrn$param_set$values <- list(size = 5, maxit = 100)
      lrn
    },
    mlr3::lrn("regr.lm")
  )

  rsmp <- .mlr3_spatial_cv(task, ncv)

  search_space <- switch(
    model_id,
    "lm" = tibble::tibble(),
    "nnet" = {
      n <- nrow(input_df)
      size_upper <- max(2, min(floor(n / 30), 16))
      expand.grid(size = seq(2, size_upper, by = 1))
    },
    "svm" = {
      expand.grid(
        cost = 10^(-2:2),
        gamma = 2^(-4:2),
        kernel = c("linear", "radial", "polynomial")
      )
    },
    "randomForest" = {
      p <- length(xvec)
      n <- nrow(input_df)
      mtry_high <- floor(p)
      expand.grid(
        mtry = seq(max(1, floor(p / 2)), mtry_high, by = 1),
        max_depth = seq(5, floor(n / 5), by = max(1, floor((floor(n / 5) - 5) / 3)))
      )
    },
    "RRF" = {
      p <- length(xvec)
      n <- nrow(input_df)
      mtry_high <- floor(p)
      expand.grid(
        mtry = seq(max(1, floor(p / 2)), mtry_high, by = 1),
        max_depth = seq(5, floor(n / 5), by = max(1, floor((floor(n / 5) - 5) / 3)))
      )
    },
    "brnn" = {
      n <- nrow(input_df)
      data.frame(size = seq(2, max(7, floor(n^(1 / 3))), by = 1))
    },
    tibble::tibble()
  )

  if (nrow(search_space) == 0) {
    cv_res <- mlr3::resample(task, learner, rsmp, store_models = FALSE)
    preds <- cv_res$prediction()

    if (is.null(preds) || length(preds$truth) == 0) {
      return(.mlr3_na_result(yvec, xvec, input_df, alg_name))
    }

    mvec <- .mlr3_metric_vector(preds$truth, preds$response)

    final_fit <- learner$clone()
    final_fit$train(task)

    pred_all <- final_fit$predict(task)$response
    residuals <- as.numeric(input_df[[yvec]]) - pred_all

    return(list(
      tuneResult = list(y = mvec, best.params = list()),
      y = as.numeric(input_df[[yvec]]),
      residuals = residuals,
      varimp = .mlr3_varimp(final_fit, alg_name, xvec)
    ))
  }

  best_metrics <- NULL
  best_params_row <- NULL
  best_learner_state <- NULL

  for (i in seq_len(nrow(search_space))) {
    learner_i <- learner$clone()
    params_list <- as.list(search_space[i, , drop = FALSE])
    tryCatch(
      {
        learner_i$param_set$values <- params_list
      },
      error = function(e) NULL
    )

    cv_res_i <- tryCatch(
      mlr3::resample(task, learner_i, rsmp, store_models = FALSE),
      error = function(e) NULL
    )

    if (!is.null(cv_res_i)) {
      preds_i <- cv_res_i$prediction()
      if (!is.null(preds_i) && length(preds_i$truth) > 0) {
        metrics_i <- .mlr3_metric_vector(preds_i$truth, preds_i$response)
        if (is.null(best_metrics) || metrics_i["RMSE"] < best_metrics["RMSE"]) {
          best_metrics <- metrics_i
          best_params_row <- i
          best_learner_state <- learner_i$param_set$values
        }
      }
    }
  }

  if (is.null(best_metrics)) {
    return(.mlr3_na_result(yvec, xvec, input_df, alg_name))
  }

  final_learner <- learner$clone()
  if (!is.null(best_learner_state)) {
    final_learner$param_set$values <- best_learner_state
  }

  final_fit <- final_learner$train(task)
  pred_all <- final_fit$predict(task)$response
  residuals <- as.numeric(input_df[[yvec]]) - pred_all

  list(
    tuneResult = list(y = best_metrics, best.params = search_space[best_params_row, , drop = FALSE]),
    y = as.numeric(input_df[[yvec]]),
    residuals = residuals,
    varimp = .mlr3_varimp(final_fit, alg_name, xvec)
  )
}

.mlr3_na_result <- function(yvec, xvec, input_df, alg_name) {
  list(
    tuneResult = list(
      y = c(RMSE = NA_real_, MAE = NA_real_, MAPE = NA_real_, expvar = NA_real_, spearmanrho = NA_real_),
      best.params = list()
    ),
    y = as.numeric(input_df[[yvec]]),
    residuals = rep(NA_real_, nrow(input_df)),
    varimp = data.frame(independent = xvec, res = rep(NA_real_, length(xvec)), stringsAsFactors = FALSE)
  )
}

.mlr3_run <- function(input_data, algs, yvec, xvec, std, ncv, seed.num, ncore, include_y = FALSE) {
  if (length(yvec) != 1) {
    stop("The task cannot run with yvec longer than 1.")
  }

  results <- algs %>%
    split(., .) %>%
    lapply(function(a) {
      fit <- tryCatch(
        {
          .mlr3_fit_single(input_data, a, yvec, xvec, std, ncv, seed.num)
        },
        error = function(e) {
          message(paste("Error fitting", a, ":", e$message))
          return(.mlr3_na_result(yvec, xvec, sf::st_set_geometry(input_data, NULL) %>% 
                                   dplyr::select(dplyr::all_of(c(yvec, xvec))), a))
        }
      )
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
  .mlr3_run(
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
  .mlr3_run(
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
      ifelse(floor(0.1 * nrow(sfd)) < 30, 30, floor(0.1 * nrow(sfd)))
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
