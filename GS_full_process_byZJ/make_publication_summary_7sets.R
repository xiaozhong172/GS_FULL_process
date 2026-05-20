rm(list = ls())

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(gridExtra)
  library(grid)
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

summary_file <- file.path(gs_cv_dir, "Model_Summary_All_Features.tsv")
fold_dir <- gs_cv_dir
out_dir <- publication_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

model_palette <- c(
  "GBLUP" = "#3B6FB6",
  "BayesLasso" = "#2A9D8F",
  "GBDT" = "#E28E2C",
  "LightGBM" = "#8C6D31",
  "RF" = "#7A7A7A",
  "XGBoost" = "#C44E52",
  "KRR" = "#8E6C8A"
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

save_grob_bundle <- function(grob, filename, width_mm = 183, height_mm = 90, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4

  ragg::agg_png(paste0(filename, ".png"), width = w, height = h, units = "in", res = dpi, background = "white")
  grid.newpage()
  grid.draw(grob)
  dev.off()

  grDevices::cairo_pdf(paste0(filename, ".pdf"), width = w, height = h, family = "Arial")
  grid.newpage()
  grid.draw(grob)
  dev.off()

  grDevices::svg(paste0(filename, ".svg"), width = w, height = h, family = "Arial")
  grid.newpage()
  grid.draw(grob)
  dev.off()

  ragg::agg_tiff(paste0(filename, ".tiff"), width = w, height = h, units = "in", res = dpi, background = "white")
  grid.newpage()
  grid.draw(grob)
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

if (!file.exists(summary_file)) {
  stop("Missing summary file: ", summary_file)
}

sum_df <- read_table(summary_file)
required_cols <- c(
  "Feature_Set",
  "Model",
  "N_Samples",
  "N_Predictors",
  "Mean_Pearson_r",
  "SD_Pearson_r",
  "Mean_MSE",
  "SD_MSE",
  "Rank"
)
missing_cols <- setdiff(required_cols, names(sum_df))
if (length(missing_cols) > 0) {
  stop("Summary file is missing columns: ", paste(missing_cols, collapse = ", "))
}

sum_df <- sum_df %>%
  mutate(
    Feature_Set = as.character(Feature_Set),
    Model = as.character(Model),
    Mean_Pearson_r = as.numeric(Mean_Pearson_r),
    SD_Pearson_r = as.numeric(SD_Pearson_r),
    Mean_MSE = as.numeric(Mean_MSE),
    SD_MSE = as.numeric(SD_MSE),
    N_Samples = as.integer(N_Samples),
    N_Predictors = as.integer(N_Predictors),
    Rank = as.integer(Rank)
  )

if (!setequal(unique(sum_df$Feature_Set), feature_levels)) {
  stop(
    "Unexpected feature set labels in summary file. Found: ",
    paste(sort(unique(sum_df$Feature_Set)), collapse = ", ")
  )
}

feature_meta <- sum_df %>%
  distinct(Feature_Set, N_Samples, N_Predictors) %>%
  mutate(Feature_Set = factor(Feature_Set, levels = feature_levels)) %>%
  arrange(Feature_Set)

feature_label_map <- setNames(
  paste0(feature_meta$Feature_Set, "\n(n=", comma(feature_meta$N_Predictors), ")"),
  as.character(feature_meta$Feature_Set)
)

model_order <- sum_df %>%
  group_by(Model) %>%
  summarise(Overall_Mean_R = mean(Mean_Pearson_r, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(Overall_Mean_R), Model) %>%
  pull(Model)

sum_df <- sum_df %>%
  mutate(
    Feature_Set = factor(Feature_Set, levels = feature_levels),
    Model = factor(Model, levels = model_order),
    Feature_Label = factor(feature_label_map[as.character(Feature_Set)], levels = unname(feature_label_map[feature_levels]))
  ) %>%
  arrange(Feature_Set, desc(Mean_Pearson_r), Mean_MSE, Model)

full_summary_file <- file.path(out_dir, "GS_publication_full_summary.tsv")
write.table(
  sum_df %>%
    mutate(
      Feature_Set = as.character(Feature_Set),
      Model = as.character(Model),
      Feature_Label = as.character(Feature_Label)
    ),
  file = full_summary_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

r_wide <- with(
  sum_df,
  tapply(
    Mean_Pearson_r,
    list(
      factor(as.character(Feature_Set), levels = feature_levels),
      factor(as.character(Model), levels = model_order)
    ),
    mean,
    na.rm = TRUE
  )
)
mse_wide <- with(
  sum_df,
  tapply(
    Mean_MSE,
    list(
      factor(as.character(Feature_Set), levels = feature_levels),
      factor(as.character(Model), levels = model_order)
    ),
    mean,
    na.rm = TRUE
  )
)

write.table(
  data.frame(Feature_Set = rownames(r_wide), as.data.frame(r_wide), check.names = FALSE),
  file = file.path(out_dir, "GS_publication_matrix_mean_r.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.table(
  data.frame(Feature_Set = rownames(mse_wide), as.data.frame(mse_wide), check.names = FALSE),
  file = file.path(out_dir, "GS_publication_matrix_mean_mse.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

best_df <- sum_df %>%
  arrange(Feature_Set, desc(Mean_Pearson_r), Mean_MSE, Model) %>%
  group_by(Feature_Set) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    Best_Model = as.character(Model),
    Feature_Set = as.character(Feature_Set),
    Feature_Label = factor(feature_label_map[Feature_Set], levels = unname(feature_label_map[feature_levels]))
  ) %>%
  select(
    Feature_Set,
    Feature_Label,
    N_Samples,
    N_Predictors,
    Best_Model,
    Mean_Pearson_r,
    SD_Pearson_r,
    Mean_MSE,
    SD_MSE,
    Rank
  )

best_table <- best_df %>%
  mutate(
    `N predictors` = comma(N_Predictors),
    `Pearson r (mean +/- SD)` = sprintf("%.3f +/- %.3f", Mean_Pearson_r, SD_Pearson_r),
    `MSE (mean +/- SD)` = sprintf("%.3f +/- %.3f", Mean_MSE, SD_MSE)
  ) %>%
  select(
    `Feature set` = Feature_Set,
    `N predictors`,
    `Best model` = Best_Model,
    `Pearson r (mean +/- SD)`,
    `MSE (mean +/- SD)`
  )

write.table(
  best_table,
  file = file.path(out_dir, "GS_publication_best_model_table.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.table(
  best_table,
  file = file.path(out_dir, "GS_publication_table.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

metrics_table <- sum_df %>%
  select(
    Feature_Set,
    Model,
    N_Samples,
    N_Predictors,
    Mean_R,
    SD_R,
    Mean_Spearman_rho,
    SD_Spearman_rho,
    Mean_R2,
    SD_R2,
    Mean_MSE,
    SD_MSE,
    Mean_RMSE,
    SD_RMSE,
    Mean_MAE,
    SD_MAE,
    Mean_MedAE,
    SD_MedAE,
    Mean_Bias,
    SD_Bias,
    Mean_AbsBias,
    SD_AbsBias,
    Mean_CCC,
    SD_CCC,
    Mean_NRMSE,
    SD_NRMSE,
    Rank
  )

write.table(
  metrics_table,
  file = file.path(out_dir, "GS_publication_metrics_table.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

table_theme <- ttheme_minimal(
  core = list(
    fg_params = list(fontsize = 9),
    bg_params = list(fill = c("#FFFFFF", "#F5F7FA"))
  ),
  colhead = list(
    fg_params = list(fontsize = 9, fontface = "bold", col = "white"),
    bg_params = list(fill = "#1F2937", col = "#1F2937")
  )
)

table_grob <- tableGrob(best_table, rows = NULL, theme = table_theme)
save_grob_bundle(table_grob, file.path(out_dir, "GS_publication_best_model_table"), width_mm = 183, height_mm = 95)
save_grob_bundle(table_grob, file.path(out_dir, "GS_publication_table"), width_mm = 183, height_mm = 95)

heat_plot <- ggplot(sum_df, aes(x = Model, y = Feature_Label, fill = Mean_Pearson_r)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(
    aes(
      label = ifelse(is.na(Mean_Pearson_r), "", sprintf("%.2f", Mean_Pearson_r)),
      color = Mean_Pearson_r > 0.10
    ),
    size = 2.5
  ) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  scale_fill_gradient2(
    low = "#4575B4",
    mid = "white",
    high = "#D73027",
    midpoint = 0,
    limits = c(-max(abs(range(sum_df$Mean_Pearson_r, na.rm = TRUE))), max(abs(range(sum_df$Mean_Pearson_r, na.rm = TRUE)))),
    na.value = "grey92",
    oob = squish,
    name = "Mean r"
  ) +
  labs(
    title = "GS comparison grid",
    subtitle = "Mean Pearson r across 10-fold CV",
    x = NULL,
    y = NULL,
    caption = "Common samples = 408; color scale shows mean Pearson r."
  ) +
  theme_classic(base_size = 6.8, base_family = "Arial") +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 6.6),
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(margin = margin(b = 3)),
    plot.caption = element_text(margin = margin(t = 4))
  ) +
  coord_equal()

save_plot_bundle(heat_plot, file.path(out_dir, "GS_publication_heatmap"), width_mm = 183, height_mm = 145)

best_plot_df <- best_df %>%
  mutate(
    Lower = Mean_Pearson_r - SD_Pearson_r,
    Upper = Mean_Pearson_r + SD_Pearson_r
  )

best_plot <- ggplot(best_plot_df, aes(x = Mean_Pearson_r, y = Feature_Label, color = Best_Model)) +
  geom_segment(aes(x = 0, xend = Mean_Pearson_r, y = Feature_Label, yend = Feature_Label), color = "grey85", linewidth = 0.6) +
  geom_errorbar(aes(xmin = Lower, xmax = Upper), orientation = "y", width = 0.18, linewidth = 0.5, color = "grey35") +
  geom_point(size = 3.0) +
  geom_text(aes(label = Best_Model), nudge_x = 0.012, hjust = 0, size = 2.7, color = "grey20") +
  scale_color_manual(values = model_palette, guide = "none") +
  scale_x_continuous(
    limits = c(
      min(best_plot_df$Lower, na.rm = TRUE) - 0.03,
      max(best_plot_df$Upper, na.rm = TRUE) + 0.08
    ),
    breaks = pretty_breaks(5)
  ) +
  labs(
    title = "Best model per feature set",
    subtitle = "Horizontal bars show mean Pearson r with +/- 1 SD across folds",
    x = "Mean Pearson r (10-fold CV)",
    y = NULL
  ) +
  theme_classic(base_size = 6.8, base_family = "Arial") +
  theme(
    axis.text.y = element_text(size = 6.6),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(margin = margin(b = 3)),
    plot.margin = margin(5.5, 18, 5.5, 5.5)
  ) +
  coord_cartesian(clip = "off")

save_plot_bundle(best_plot, file.path(out_dir, "GS_publication_best_model_overview"), width_mm = 183, height_mm = 110)

fold_list <- lapply(seq_len(nrow(best_df)), function(i) {
  feature <- best_df$Feature_Set[i]
  model <- best_df$Best_Model[i]
  fold_file <- file.path(fold_dir, paste0("Fold_Accuracy_", feature, ".tsv"))
  if (!file.exists(fold_file)) {
    stop("Missing fold file: ", fold_file)
  }
  fold_df <- read_table(fold_file)
  if (!(model %in% names(fold_df))) {
    stop("Fold file does not contain the best model column: ", model, " in ", fold_file)
  }
  data.frame(
    Feature_Set = feature,
    Feature_Label = unname(feature_label_map[feature]),
    Best_Model = model,
    Fold = fold_df$Fold,
    Pearson_r = as.numeric(fold_df[[model]]),
    stringsAsFactors = FALSE
  )
})

fold_df <- bind_rows(fold_list) %>%
  mutate(
    Feature_Set = factor(Feature_Set, levels = feature_levels),
    Feature_Label = factor(Feature_Label, levels = unname(feature_label_map[feature_levels])),
    Best_Model = factor(Best_Model, levels = model_order)
  )

stability_plot <- ggplot(fold_df, aes(x = Feature_Label, y = Pearson_r, fill = Feature_Set)) +
  geom_boxplot(width = 0.65, outlier.shape = NA, linewidth = 0.35, alpha = 0.80) +
  geom_jitter(width = 0.10, height = 0, size = 1.2, alpha = 0.70, color = "grey20") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey45") +
  scale_fill_manual(values = feature_palette, guide = "none") +
  scale_y_continuous(breaks = pretty_breaks(5)) +
  labs(
    title = "Fold-wise stability of the best model",
    subtitle = "10-fold Pearson r distribution for the selected best model within each feature set",
    x = NULL,
    y = "Fold Pearson r"
  ) +
  theme_classic(base_size = 6.8, base_family = "Arial") +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(margin = margin(b = 3))
  )

save_plot_bundle(stability_plot, file.path(out_dir, "GS_publication_fold_stability"), width_mm = 183, height_mm = 110)

cat("\nPublication summary package complete.\n")
cat("Outputs written to: ", out_dir, "\n", sep = "")
cat("Tables:\n")
cat("  ", file.path(out_dir, "GS_publication_best_model_table.tsv"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_publication_full_summary.tsv"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_publication_metrics_table.tsv"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_publication_matrix_mean_r.tsv"), "\n", sep = "")
cat("Figures:\n")
cat("  ", file.path(out_dir, "GS_publication_best_model_table.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_publication_heatmap.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_publication_best_model_overview.pdf"), "\n", sep = "")
cat("  ", file.path(out_dir, "GS_publication_fold_stability.pdf"), "\n", sep = "")
