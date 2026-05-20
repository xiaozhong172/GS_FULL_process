rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(scales)
  library(ragg)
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

metrics_file <- file.path(publication_dir, "GS_publication_metrics_table.tsv")
out_dir <- file.path(publication_dir, "GS_metric_visuals")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

metric_family_assoc <- c("Mean_R", "Mean_Spearman_rho", "Mean_R2", "Mean_CCC")
metric_family_error <- c("Mean_MSE", "Mean_RMSE", "Mean_MAE", "Mean_MedAE", "Mean_AbsBias", "Mean_NRMSE")

metric_titles <- c(
  Mean_R = "R",
  Mean_Spearman_rho = "Spearman rho",
  Mean_R2 = "R2",
  Mean_MSE = "MSE",
  Mean_RMSE = "RMSE",
  Mean_MAE = "MAE",
  Mean_MedAE = "MedAE",
  Mean_Bias = "Bias",
  Mean_AbsBias = "AbsBias",
  Mean_CCC = "CCC",
  Mean_NRMSE = "NRMSE"
)

metric_digits <- c(
  Mean_R = 2,
  Mean_Spearman_rho = 2,
  Mean_R2 = 2,
  Mean_MSE = 2,
  Mean_RMSE = 2,
  Mean_MAE = 2,
  Mean_MedAE = 2,
  Mean_Bias = 2,
  Mean_AbsBias = 2,
  Mean_CCC = 2,
  Mean_NRMSE = 2
)

feature_palette <- c(
  "CDS" = "#7A7A7A",
  "PCA" = "#56B4E9",
  "GWAS_thr3" = "#0072B2",
  "GWAS_thr3_5" = "#009E73",
  "GWAS_thr4" = "#E69F00",
  "GWAS_thr4_5" = "#D55E00",
  "GWAS_thr5" = "#CC79A7"
)

theme_nature_contract <- function(base_size = 6.8, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.4),
      legend.title = element_text(size = base_size - 0.2),
      legend.text = element_text(size = base_size - 0.6),
      strip.text = element_text(size = base_size - 0.2, face = "bold"),
      plot.title = element_text(size = base_size + 0.6, face = "bold"),
      plot.subtitle = element_text(size = base_size - 0.1),
      plot.caption = element_text(size = base_size - 1.0, colour = "grey30"),
      panel.grid = element_blank()
    )
}

theme_set(theme_nature_contract())

save_plot_bundle <- function(plot, filename, width_mm = 183, height_mm = 120, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4

  ragg::agg_png(paste0(filename, ".png"), width = w, height = h, units = "in", res = dpi, background = "white")
  print(plot)
  dev.off()

  grDevices::cairo_pdf(paste0(filename, ".pdf"), width = w, height = h, family = "Arial")
  print(plot)
  dev.off()

  grDevices::svg(paste0(filename, ".svg"), width = w, height = h, family = "Arial")
  print(plot)
  dev.off()

  ragg::agg_tiff(paste0(filename, ".tiff"), width = w, height = h, units = "in", res = dpi, background = "white")
  print(plot)
  dev.off()
}

read_table <- function(path) {
  read.delim(
    path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
}

if (!file.exists(metrics_file)) {
  stop("Missing metrics file: ", metrics_file)
}

df <- read_table(metrics_file)
required <- c(
  "Feature_Set", "Model", "N_Samples", "N_Predictors",
  "Mean_R", "SD_R", "Mean_Spearman_rho", "SD_Spearman_rho",
  "Mean_R2", "SD_R2", "Mean_MSE", "SD_MSE", "Mean_RMSE", "SD_RMSE",
  "Mean_MAE", "SD_MAE", "Mean_MedAE", "SD_MedAE", "Mean_Bias", "SD_Bias",
  "Mean_AbsBias", "SD_AbsBias", "Mean_CCC", "SD_CCC", "Mean_NRMSE", "SD_NRMSE",
  "Rank"
)
missing_cols <- setdiff(required, names(df))
if (length(missing_cols) > 0) {
  stop("Metrics table is missing columns: ", paste(missing_cols, collapse = ", "))
}

df <- df %>%
  mutate(
    Feature_Set = factor(Feature_Set, levels = feature_levels),
    Model = as.character(Model),
    N_Samples = as.integer(N_Samples),
    N_Predictors = as.integer(N_Predictors)
  )

model_order <- df %>%
  group_by(Model) %>%
  summarise(score = mean(Mean_R, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(score), Model) %>%
  pull(Model)

df <- df %>%
  arrange(Feature_Set)

feature_label_map <- df %>%
  distinct(Feature_Set, N_Predictors) %>%
  arrange(Feature_Set) %>%
  mutate(
    Feature_Label = paste0(as.character(Feature_Set), "\n(n=", comma(N_Predictors), ")")
  )

df <- df %>%
  mutate(
    Model = factor(Model, levels = model_order),
    Feature_Label = factor(
      feature_label_map$Feature_Label[match(as.character(Feature_Set), as.character(feature_label_map$Feature_Set))],
      levels = as.character(feature_label_map$Feature_Label)
    )
  )

signed_z <- function(x, higher_better = TRUE) {
  z <- as.numeric(scale(x))
  if (!higher_better) z <- -z
  z
}

make_metric_heatmap <- function(
    data,
    metric_col,
    family = c("assoc", "error", "bias"),
    title = NULL,
    subtitle = NULL,
    orientation = c("feature_rows", "model_rows")
) {
  family <- match.arg(family)
  orientation <- match.arg(orientation)
  raw <- data[[metric_col]]

  score <- if (family == "bias") {
    raw
  } else if (family == "error") {
    signed_z(raw, higher_better = FALSE)
  } else {
    signed_z(raw, higher_better = TRUE)
  }

  if (family == "bias") {
    max_abs <- max(abs(raw), na.rm = TRUE)
    fill_scale <- scale_fill_gradient2(
      low = "#4575B4",
      mid = "white",
      high = "#D73027",
      midpoint = 0,
      limits = c(-max_abs, max_abs),
      oob = squish,
      name = "Bias"
    )
  } else {
    fill_scale <- scale_fill_gradient2(
      low = "#4575B4",
      mid = "white",
      high = "#D73027",
      midpoint = 0,
      limits = c(-2.5, 2.5),
      oob = squish,
      name = "z-score"
    )
  }

  label_digits <- metric_digits[[metric_col]]
  plot_df <- data.frame(
    Feature_Label = data$Feature_Label,
    Model = data$Model,
    raw = raw,
    score = score,
    label = ifelse(is.na(raw), "", formatC(raw, format = "f", digits = label_digits)),
    text_color = ifelse(abs(score) > if (family == "bias") max_abs * 0.55 else 1.15, "light", "dark"),
    stringsAsFactors = FALSE
  )

  if (orientation == "feature_rows") {
    plot_df$x <- plot_df$Model
    plot_df$y <- plot_df$Feature_Label
  } else {
    plot_df$x <- plot_df$Feature_Label
    plot_df$y <- plot_df$Model
  }

  ggplot(plot_df, aes(x = x, y = y, fill = score)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = label, color = text_color), size = 2.55) +
    scale_color_manual(values = c(dark = "black", light = "white"), guide = "none") +
    fill_scale +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL
    ) +
    theme_classic(base_size = 6.8, base_family = "Arial") +
    theme(
      axis.text.x = element_text(angle = ifelse(orientation == "feature_rows", 35, 25), hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 6.6),
      legend.position = "right",
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(margin = margin(b = 3))
    ) +
    coord_equal()
}

assoc_plots <- lapply(metric_family_assoc, function(metric_col) {
  make_metric_heatmap(
    df,
    metric_col = metric_col,
    family = "assoc",
    title = metric_titles[[metric_col]],
    subtitle = "Higher standardized score = better performance"
  )
})

error_plots <- lapply(metric_family_error, function(metric_col) {
  make_metric_heatmap(
    df,
    metric_col = metric_col,
    family = "error",
    title = metric_titles[[metric_col]],
    subtitle = "Higher standardized score = lower error"
  )
})

bias_plot <- make_metric_heatmap(
  df,
  metric_col = "Mean_Bias",
  family = "bias",
  title = "Bias",
  subtitle = "Zero-centered calibration bias; negative values indicate underprediction"
)

assoc_grid <- wrap_plots(assoc_plots, ncol = 2) +
  plot_annotation(
    title = "Association-style metrics across model-feature combinations",
    subtitle = "Colors encode standardized scores within each metric; cell labels show raw means"
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right", plot.title = element_text(face = "bold"))

error_grid <- wrap_plots(error_plots, ncol = 3) +
  plot_annotation(
    title = "Error-style metrics across model-feature combinations",
    subtitle = "Colors encode standardized scores within each metric; cell labels show raw means"
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right", plot.title = element_text(face = "bold"))

model_family_metrics <- c("Mean_R", "Mean_RMSE", "Mean_MAE", "Mean_Bias", "Mean_CCC")
model_titles <- metric_titles[model_family_metrics]

model_plots <- lapply(model_family_metrics, function(metric_col) {
  family <- if (metric_col == "Mean_Bias") "bias" else if (metric_col %in% metric_family_error) "error" else "assoc"
  make_metric_heatmap(
    df,
    metric_col = metric_col,
    family = family,
    title = model_titles[[metric_col]],
    subtitle = "Rows = models; columns = feature sets",
    orientation = "model_rows"
  )
})

model_grid <- wrap_plots(model_plots, ncol = 2) +
  plot_annotation(
    title = "Model-centric comparison across input feature sets",
    subtitle = "This view makes it easy to compare models directly and to read each model across inputs"
  ) +
  plot_layout(guides = "collect") & 
  theme(legend.position = "right", plot.title = element_text(face = "bold"))

compare_r_model <- make_metric_heatmap(
  df,
  metric_col = "Mean_R",
  family = "assoc",
  title = "Pearson r",
  subtitle = "Rows = models; columns = feature sets",
  orientation = "model_rows"
)

compare_r_feature <- make_metric_heatmap(
  df,
  metric_col = "Mean_R",
  family = "assoc",
  title = "Pearson r",
  subtitle = "Rows = feature sets; columns = models",
  orientation = "feature_rows"
)

compare_rmse_model <- make_metric_heatmap(
  df,
  metric_col = "Mean_RMSE",
  family = "error",
  title = "RMSE",
  subtitle = "Rows = models; columns = feature sets",
  orientation = "model_rows"
)

compare_rmse_feature <- make_metric_heatmap(
  df,
  metric_col = "Mean_RMSE",
  family = "error",
  title = "RMSE",
  subtitle = "Rows = feature sets; columns = models",
  orientation = "feature_rows"
)

compare_grid <- (
  (compare_r_model | compare_r_feature) /
    (compare_rmse_model | compare_rmse_feature)
) +
  plot_annotation(
    title = "Bidirectional comparison of models and input features",
    subtitle = "Top row: Pearson r. Bottom row: RMSE. Left column: models across feature sets. Right column: feature sets across models."
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right", plot.title = element_text(face = "bold"))

best_df <- df %>%
  filter(Rank == 1) %>%
  mutate(
    AbsBias = abs(Mean_Bias),
    label = as.character(Model),
    Feature_Set = factor(Feature_Set, levels = feature_levels)
  )

tradeoff_plot <- ggplot(best_df, aes(x = Mean_RMSE, y = Mean_R, color = Feature_Set)) +
  geom_vline(xintercept = median(df$Mean_RMSE, na.rm = TRUE), linetype = "dashed", linewidth = 0.35, color = "grey60") +
  geom_hline(yintercept = median(df$Mean_R, na.rm = TRUE), linetype = "dashed", linewidth = 0.35, color = "grey60") +
  geom_point(size = 3.6) +
  geom_text(aes(label = label), nudge_y = 0.012, size = 2.8, color = "grey18") +
  scale_color_manual(values = feature_palette, name = "Feature set") +
  scale_x_continuous(breaks = pretty_breaks(5)) +
  scale_y_continuous(breaks = pretty_breaks(5)) +
  labs(
    title = "Best-model tradeoff across feature sets",
    subtitle = "Each point is the best model for a feature set; labels show the selected model",
    x = "Mean RMSE (10-fold CV)",
    y = "Mean Pearson r (10-fold CV)"
  ) +
  theme_classic(base_size = 6.8, base_family = "Arial") +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(margin = margin(b = 3))
  )

corr_vars <- c(
  "Mean_R",
  "Mean_Spearman_rho",
  "Mean_R2",
  "Mean_MSE",
  "Mean_RMSE",
  "Mean_MAE",
  "Mean_MedAE",
  "Mean_Bias",
  "Mean_AbsBias",
  "Mean_CCC",
  "Mean_NRMSE"
)

corr_mat <- cor(df[, corr_vars], use = "pairwise.complete.obs", method = "spearman")
corr_order <- c(
  "Mean_R",
  "Mean_Spearman_rho",
  "Mean_R2",
  "Mean_CCC",
  "Mean_MSE",
  "Mean_RMSE",
  "Mean_MAE",
  "Mean_MedAE",
  "Mean_NRMSE",
  "Mean_AbsBias",
  "Mean_Bias"
)

corr_long <- do.call(rbind, lapply(seq_along(corr_order), function(i) {
  data.frame(
    Metric_X = corr_order[i],
    Metric_Y = corr_order,
    Correlation = corr_mat[corr_order[i], corr_order],
    stringsAsFactors = FALSE
  )
}))

corr_long$Metric_X <- factor(corr_long$Metric_X, levels = corr_order)
corr_long$Metric_Y <- factor(corr_long$Metric_Y, levels = rev(corr_order))

corr_plot <- ggplot(corr_long, aes(x = Metric_X, y = Metric_Y, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.3) +
  scale_fill_gradient2(
    low = "#4575B4",
    mid = "white",
    high = "#D73027",
    midpoint = 0,
    limits = c(-1, 1),
    oob = squish,
    name = "Spearman\nrho"
  ) +
  labs(
    title = "Metric correlation structure",
    subtitle = "Spearman correlations across all 49 model-feature combinations",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 6.8, base_family = "Arial") +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 6.2),
    axis.text.y = element_text(size = 6.2),
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(margin = margin(b = 3))
  ) +
  coord_equal()

save_plot_bundle(assoc_grid, file.path(out_dir, "GS_metric_association_grid"), width_mm = 183, height_mm = 145)
save_plot_bundle(error_grid, file.path(out_dir, "GS_metric_error_grid"), width_mm = 183, height_mm = 180)
save_plot_bundle(model_grid, file.path(out_dir, "GS_metric_model_grid"), width_mm = 183, height_mm = 165)
save_plot_bundle(compare_grid, file.path(out_dir, "GS_metric_bidirectional_compare"), width_mm = 183, height_mm = 190)
save_plot_bundle(bias_plot, file.path(out_dir, "GS_metric_bias_heatmap"), width_mm = 183, height_mm = 90)
save_plot_bundle(corr_plot, file.path(out_dir, "GS_metric_correlation_heatmap"), width_mm = 183, height_mm = 140)
save_plot_bundle(tradeoff_plot, file.path(out_dir, "GS_metric_best_model_tradeoff"), width_mm = 183, height_mm = 105)

cat("\nGS metric visualization package complete.\n")
cat("Outputs written to: ", out_dir, "\n", sep = "")
cat("Figures:\n")
cat("  ", file.path(out_dir, "GS_metric_association_grid.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_metric_error_grid.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_metric_model_grid.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_metric_bidirectional_compare.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_metric_bias_heatmap.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_metric_correlation_heatmap.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_metric_best_model_tradeoff.pdf"), "\n", sep = "")
