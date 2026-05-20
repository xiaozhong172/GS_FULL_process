rm(list = ls())

suppressPackageStartupMessages({
  library(BGLR)
  library(randomForest)
  library(xgboost)
  library(lightgbm)
  library(gbm)
  library(kernlab)
  library(caret)
})

resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_idx <- grep("^--file=", args)
  if (length(file_idx) > 0) {
    script_file <- sub("^--file=", "", args[file_idx][1])
    if (nzchar(script_file)) {
      return(dirname(normalizePath(script_file, winslash = "/", mustWork = FALSE)))
    }
  }

  if (exists("ofile", inherits = FALSE)) {
    ofile <- get("ofile", inherits = FALSE)
    if (is.character(ofile) && length(ofile) > 0 && nzchar(ofile[1])) {
      return(dirname(normalizePath(ofile[1], winslash = "/", mustWork = FALSE)))
    }
  }

  if (exists("ofile", envir = parent.frame(), inherits = FALSE)) {
    ofile <- get("ofile", envir = parent.frame())
    if (is.character(ofile) && length(ofile) > 0 && nzchar(ofile[1])) {
      return(dirname(normalizePath(ofile[1], winslash = "/", mustWork = FALSE)))
    }
  }

  fallback_dir <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  if (file.exists(file.path(fallback_dir, "gs_common.R"))) {
    return(fallback_dir)
  }

  stop(
    "Unable to determine workflow directory. ",
    "Run this script with Rscript, or set the working directory to GS_full_process before source()."
  )
}

script_dir <- resolve_script_dir()
source(file.path(script_dir, "gs_common.R"))

pheno_file <- default_blup_file
feature_sets <- standard_feature_sets()
out_dir <- gs_cv_dir
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

feature_paths <- unlist(feature_sets, use.names = FALSE)
if (!file.exists(pheno_file)) {
  stop("Missing BLUP file: ", pheno_file)
}
missing_features <- feature_paths[!file.exists(feature_paths)]
if (length(missing_features) > 0) {
  stop("Missing feature files: ", paste(missing_features, collapse = ", "))
}

set.seed(2026)

bglr_iter <- 1200
bglr_burn <- 400
n_trees <- 200
xgb_rounds <- 200
lgb_rounds <- 200

read_table <- function(path) {
  read.delim(
    path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
}

find_sample_column <- function(nms) {
  lowered <- tolower(trimws(nms))
  candidates <- c("genotype", "sample_id", "sampleid", "sample", "id", "taxa")
  hit <- which(lowered %in% candidates)
  if (length(hit) > 0) {
    return(hit[1])
  }
  return(1L)
}

load_pheno <- function(path) {
  df <- read_table(path)
  geno_idx <- which(tolower(trimws(names(df))) %in% c("genotype", "sample_id", "sampleid", "sample", "id", "taxa"))
  if (length(geno_idx) == 0) {
    stop("Phenotype file must contain a genotype/sample column.")
  }
  names(df)[geno_idx[1]] <- "genotype"

  blup_idx <- which(tolower(trimws(names(df))) %in% c("blup"))
  if (length(blup_idx) == 0) {
    stop("Phenotype file must contain a 'blup' column.")
  }
  names(df)[blup_idx[1]] <- "blup"

  df$genotype <- trimws(as.character(df$genotype))
  df$blup <- as.numeric(df$blup)
  if (anyDuplicated(df$genotype)) {
    stop("Phenotype file contains duplicated genotype IDs.")
  }
  df <- df[!is.na(df$genotype) & df$genotype != "" & !is.na(df$blup), c("genotype", "blup")]
  rownames(df) <- NULL
  df
}

load_features <- function(path) {
  df <- read_table(path)
  sample_col <- find_sample_column(names(df))
  names(df)[sample_col] <- "genotype"
  df$genotype <- trimws(as.character(df$genotype))
  df <- df[!is.na(df$genotype) & df$genotype != "", , drop = FALSE]
  if (anyDuplicated(df$genotype)) {
    stop("Feature file contains duplicated sample IDs: ", path)
  }
  feature_cols <- setdiff(names(df), "genotype")
  if (length(feature_cols) < 1) {
    stop("Feature file has no numeric feature columns: ", path)
  }

  feature_mat <- as.matrix(df[, feature_cols, drop = FALSE])
  storage.mode(feature_mat) <- "numeric"
  rownames(feature_mat) <- df$genotype

  list(
    ids = rownames(feature_mat),
    X = feature_mat
  )
}

prepare_feature_matrix <- function(feature_mat, feature_label) {
  feature_mat <- as.matrix(feature_mat)
  storage.mode(feature_mat) <- "numeric"

  sd_vec <- apply(feature_mat, 2, sd, na.rm = TRUE)
  keep <- is.finite(sd_vec) & sd_vec > 0
  feature_mat <- feature_mat[, keep, drop = FALSE]
  if (ncol(feature_mat) < 2) {
    stop("Not enough variable features after filtering zero-variance columns: ", feature_label)
  }

  if (anyNA(feature_mat)) {
    for (j in seq_len(ncol(feature_mat))) {
      idx <- is.na(feature_mat[, j])
      if (any(idx)) {
        feature_mat[idx, j] <- mean(feature_mat[, j], na.rm = TRUE)
      }
    }
  }

  feature_mat <- scale(feature_mat)
  feature_mat <- as.matrix(feature_mat)
  feature_mat
}

safe_cor <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth)
  if (sum(ok) < 3) return(NA_real_)
  if (sd(pred[ok]) == 0 || sd(truth[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(pred[ok], truth[ok]))
}

safe_mse <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth)
  if (sum(ok) == 0) return(NA_real_)
  mean((pred[ok] - truth[ok])^2)
}

safe_rmse <- function(pred, truth) {
  mse <- safe_mse(pred, truth)
  if (is.na(mse)) return(NA_real_)
  sqrt(mse)
}

safe_mae <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth)
  if (sum(ok) == 0) return(NA_real_)
  mean(abs(pred[ok] - truth[ok]))
}

safe_medae <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth)
  if (sum(ok) == 0) return(NA_real_)
  median(abs(pred[ok] - truth[ok]))
}

safe_bias <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth)
  if (sum(ok) == 0) return(NA_real_)
  mean(pred[ok] - truth[ok])
}

safe_abs_bias <- function(pred, truth) {
  bias <- safe_bias(pred, truth)
  if (is.na(bias)) return(NA_real_)
  abs(bias)
}

safe_r2 <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth)
  if (sum(ok) < 2) return(NA_real_)
  truth_ok <- truth[ok]
  pred_ok <- pred[ok]
  sst <- sum((truth_ok - mean(truth_ok))^2)
  if (!is.finite(sst) || sst <= 0) return(NA_real_)
  sse <- sum((pred_ok - truth_ok)^2)
  1 - sse / sst
}

safe_spearman <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth)
  if (sum(ok) < 3) return(NA_real_)
  if (sd(pred[ok]) == 0 || sd(truth[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(pred[ok], truth[ok], method = "spearman"))
}

safe_ccc <- function(pred, truth) {
  ok <- is.finite(pred) & is.finite(truth)
  if (sum(ok) < 3) return(NA_real_)
  pred_ok <- pred[ok]
  truth_ok <- truth[ok]
  var_pred <- stats::var(pred_ok)
  var_truth <- stats::var(truth_ok)
  if (!is.finite(var_pred) || !is.finite(var_truth)) return(NA_real_)
  denom <- var_pred + var_truth + (mean(pred_ok) - mean(truth_ok))^2
  if (!is.finite(denom) || denom == 0) return(NA_real_)
  2 * stats::cov(pred_ok, truth_ok) / denom
}

safe_nrmse <- function(pred, truth) {
  rmse <- safe_rmse(pred, truth)
  ok <- is.finite(pred) & is.finite(truth)
  if (is.na(rmse) || sum(ok) < 2) return(NA_real_)
  truth_sd <- stats::sd(truth[ok])
  if (!is.finite(truth_sd) || truth_sd == 0) return(NA_real_)
  rmse / truth_sd
}

calc_regression_metrics <- function(pred, truth) {
  c(
    R = safe_cor(pred, truth),
    Spearman_rho = safe_spearman(pred, truth),
    R2 = safe_r2(pred, truth),
    MSE = safe_mse(pred, truth),
    RMSE = safe_rmse(pred, truth),
    MAE = safe_mae(pred, truth),
    MedAE = safe_medae(pred, truth),
    Bias = safe_bias(pred, truth),
    AbsBias = safe_abs_bias(pred, truth),
    CCC = safe_ccc(pred, truth),
    NRMSE = safe_nrmse(pred, truth)
  )
}

run_models <- function(X, y, ids, feature_label, folds, out_dir) {
  model_names <- c("GBLUP", "BayesLasso", "GBDT", "KRR", "LightGBM", "RF", "XGBoost")
  metric_names <- c("R", "Spearman_rho", "R2", "MSE", "RMSE", "MAE", "MedAE", "Bias", "AbsBias", "CCC", "NRMSE")
  n <- nrow(X)
  n_folds <- length(folds)

  pred_mat <- matrix(NA_real_, nrow = n, ncol = length(model_names))
  colnames(pred_mat) <- model_names
  rownames(pred_mat) <- ids

  metric_mats <- lapply(metric_names, function(x) {
    mat <- matrix(NA_real_, nrow = n_folds, ncol = length(model_names))
    colnames(mat) <- model_names
    rownames(mat) <- paste0("Fold_", seq_len(n_folds))
    mat
  })
  names(metric_mats) <- metric_names

  g_mat <- tcrossprod(X) / ncol(X)

  message("Feature set: ", feature_label)
  message("  Samples: ", n)
  message("  Predictors: ", ncol(X))

  for (i in seq_along(folds)) {
    test_idx <- folds[[i]]
    train_idx <- setdiff(seq_len(n), test_idx)

    x_train <- X[train_idx, , drop = FALSE]
    x_test <- X[test_idx, , drop = FALSE]
    y_train <- y
    y_train[test_idx] <- NA_real_
    y_train_ml <- y[train_idx]
    y_test <- y[test_idx]

    message("  Fold ", i, "/", n_folds)

    fit_gblup <- tryCatch(
      BGLR(
        y = y_train,
        ETA = list(list(K = g_mat, model = "RKHS")),
        nIter = bglr_iter,
        burnIn = bglr_burn,
        verbose = FALSE
      ),
      error = function(e) e
    )
    if (!inherits(fit_gblup, "error")) {
      pred_mat[test_idx, "GBLUP"] <- fit_gblup$yHat[test_idx]
    }

    fit_bl <- tryCatch(
      BGLR(
        y = y_train,
        ETA = list(list(X = X, model = "BL")),
        nIter = bglr_iter,
        burnIn = bglr_burn,
        verbose = FALSE
      ),
      error = function(e) e
    )
    if (!inherits(fit_bl, "error")) {
      pred_mat[test_idx, "BayesLasso"] <- fit_bl$yHat[test_idx]
    }

    fit_rf <- tryCatch(
      randomForest(
        x = x_train,
        y = y_train_ml,
        ntree = n_trees,
        mtry = max(1, floor(sqrt(ncol(x_train))))
      ),
      error = function(e) e
    )
    if (!inherits(fit_rf, "error")) {
      pred_mat[test_idx, "RF"] <- as.numeric(predict(fit_rf, x_test))
    }

    train_df <- data.frame(y = y_train_ml, as.data.frame(x_train), check.names = TRUE)
    test_df <- data.frame(as.data.frame(x_test), check.names = TRUE)
    names(test_df) <- names(train_df)[-1]
    fit_gbdt <- tryCatch(
      gbm(
        y ~ .,
        data = train_df,
        distribution = "gaussian",
        n.trees = n_trees,
        interaction.depth = min(3, max(1, floor(ncol(x_train) / 5))),
        shrinkage = 0.05,
        bag.fraction = 0.8,
        verbose = FALSE
      ),
      error = function(e) e
    )
    if (!inherits(fit_gbdt, "error")) {
      pred_mat[test_idx, "GBDT"] <- as.numeric(predict(fit_gbdt, newdata = test_df, n.trees = n_trees))
    }

    fit_krr <- tryCatch(
      gausspr(x = x_train, y = y_train_ml, variance.model = TRUE),
      error = function(e) e
    )
    if (!inherits(fit_krr, "error")) {
      pred_mat[test_idx, "KRR"] <- as.numeric(predict(fit_krr, x_test))
    }

    dtrain_lgb <- lgb.Dataset(data = x_train, label = y_train_ml)
    fit_lgb <- tryCatch(
      lgb.train(
        params = list(
          objective = "regression",
          metric = "rmse",
          learning_rate = 0.05,
          max_depth = -1,
          num_leaves = 31,
          feature_fraction = 0.8,
          bagging_fraction = 0.8,
          bagging_freq = 1,
          verbose = -1
        ),
        data = dtrain_lgb,
        nrounds = lgb_rounds,
        verbose = -1
      ),
      error = function(e) e
    )
    if (!inherits(fit_lgb, "error")) {
      pred_mat[test_idx, "LightGBM"] <- as.numeric(predict(fit_lgb, x_test))
    }

    dtrain_xgb <- xgb.DMatrix(data = x_train, label = y_train_ml)
    fit_xgb <- tryCatch(
      xgb.train(
        params = list(
          objective = "reg:squarederror",
          eval_metric = "rmse",
          max_depth = max(2, min(6, ncol(x_train))),
          eta = 0.05,
          subsample = 0.8,
          colsample_bytree = 0.8
        ),
        data = dtrain_xgb,
        nrounds = xgb_rounds,
        verbose = 0
      ),
      error = function(e) e
    )
    if (!inherits(fit_xgb, "error")) {
      pred_mat[test_idx, "XGBoost"] <- as.numeric(predict(fit_xgb, x_test))
    }

    for (m in model_names) {
      fold_metrics <- calc_regression_metrics(pred_mat[test_idx, m], y_test)
      for (metric_nm in names(fold_metrics)) {
        metric_mats[[metric_nm]][i, m] <- fold_metrics[[metric_nm]]
      }
    }
  }

  summary_df <- data.frame(
    Feature_Set = feature_label,
    Model = model_names,
    N_Samples = n,
    N_Predictors = ncol(X),
    stringsAsFactors = FALSE
  )
  for (metric_nm in metric_names) {
    summary_df[[paste0("Mean_", metric_nm)]] <- colMeans(metric_mats[[metric_nm]], na.rm = TRUE)
    summary_df[[paste0("SD_", metric_nm)]] <- apply(metric_mats[[metric_nm]], 2, sd, na.rm = TRUE)
  }
  summary_df$Mean_Pearson_r <- summary_df$Mean_R
  summary_df$SD_Pearson_r <- summary_df$SD_R
  summary_df <- summary_df[order(-summary_df$Mean_Pearson_r, summary_df$Mean_MSE), ]
  summary_df$Rank <- seq_len(nrow(summary_df))

  pred_df <- data.frame(genotype = ids, pred_mat, check.names = FALSE)
  fold_acc_df <- data.frame(Fold = rownames(metric_mats$R), metric_mats$R, check.names = FALSE)
  fold_mse_df <- data.frame(Fold = rownames(metric_mats$MSE), metric_mats$MSE, check.names = FALSE)

  fold_metrics_df <- do.call(rbind, lapply(seq_len(n_folds), function(i) {
    do.call(rbind, lapply(model_names, function(m) {
      data.frame(
        Fold = rownames(metric_mats$R)[i],
        Model = m,
        R = metric_mats$R[i, m],
        Spearman_rho = metric_mats$Spearman_rho[i, m],
        R2 = metric_mats$R2[i, m],
        MSE = metric_mats$MSE[i, m],
        RMSE = metric_mats$RMSE[i, m],
        MAE = metric_mats$MAE[i, m],
        MedAE = metric_mats$MedAE[i, m],
        Bias = metric_mats$Bias[i, m],
        AbsBias = metric_mats$AbsBias[i, m],
        CCC = metric_mats$CCC[i, m],
        NRMSE = metric_mats$NRMSE[i, m],
        stringsAsFactors = FALSE
      )
    }))
  }))

  write.table(
    pred_df,
    file = file.path(out_dir, paste0("Predictions_", feature_label, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  write.table(
    fold_acc_df,
    file = file.path(out_dir, paste0("Fold_Accuracy_", feature_label, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  write.table(
    fold_mse_df,
    file = file.path(out_dir, paste0("Fold_MSE_", feature_label, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  write.table(
    fold_metrics_df,
    file = file.path(out_dir, paste0("Fold_Metrics_", feature_label, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  write.table(
    summary_df,
    file = file.path(out_dir, paste0("Model_Summary_", feature_label, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )

  list(
    summary = summary_df,
    fold_acc = metric_mats$R,
    fold_mse = metric_mats$MSE,
    fold_metrics = fold_metrics_df,
    predictions = pred_df
  )
}

pheno <- load_pheno(pheno_file)
feature_objects <- lapply(feature_sets, load_features)

common_ids <- pheno$genotype
for (feature_label in names(feature_objects)) {
  common_ids <- common_ids[common_ids %in% feature_objects[[feature_label]]$ids]
}
if (length(common_ids) < 10) {
  stop("Too few overlapping samples across phenotype and all feature sets: ", length(common_ids))
}

pheno_common <- pheno[match(common_ids, pheno$genotype), , drop = FALSE]
if (anyNA(pheno_common$genotype)) {
  stop("Failed to align phenotype rows to the common sample set.")
}

folds <- createFolds(pheno_common$blup, k = 10, list = TRUE, returnTrain = FALSE)

message("Common samples across all feature sets: ", length(common_ids))

all_results <- list()

for (feature_label in names(feature_sets)) {
  feat <- feature_objects[[feature_label]]
  idx <- match(common_ids, feat$ids)
  if (anyNA(idx)) {
    stop("Feature set is missing one or more common samples: ", feature_label)
  }

  feature_mat <- feat$X[idx, , drop = FALSE]
  rownames(feature_mat) <- common_ids
  feature_mat <- prepare_feature_matrix(feature_mat, feature_label)
  if (!identical(rownames(feature_mat), common_ids)) {
    stop("Feature matrix row order changed unexpectedly: ", feature_label)
  }

  res <- run_models(
    X = feature_mat,
    y = pheno_common$blup,
    ids = common_ids,
    feature_label = feature_label,
    folds = folds,
    out_dir = out_dir
  )
  all_results[[feature_label]] <- res
}

combined_summary <- do.call(rbind, lapply(names(all_results), function(nm) {
  all_results[[nm]]$summary
}))
rownames(combined_summary) <- NULL

best_by_feature <- do.call(rbind, lapply(names(all_results), function(nm) {
  s <- all_results[[nm]]$summary
  s[1, c("Feature_Set", "Model", "Mean_Pearson_r", "Mean_MSE", "Rank")]
}))
rownames(best_by_feature) <- NULL

write.table(
  combined_summary,
  file = file.path(out_dir, "Model_Summary_All_Features.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.table(
  best_by_feature,
  file = file.path(out_dir, "Best_Model_By_Feature.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("\n=== 7-model + 10-fold CV complete ===\n")
print(combined_summary)
cat("\nBest model by feature set:\n")
print(best_by_feature)
cat("\nResults written to: ", out_dir, "\n", sep = "")
