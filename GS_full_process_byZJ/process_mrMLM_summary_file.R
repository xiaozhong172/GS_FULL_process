library(data.table)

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
if (!file.exists(python_exe)) {
  stop("Configured Python path does not exist: ", python_exe)
}

geno_file <- default_hmp_file
summary_file <- default_mrmlm_summary_file
helper_script <- file.path(script_dir, "mrmlm_extract_features.py")
out_root <- gwas_feature_dir
flank_bp <- 90000
thresholds <- c(3, 3.5, 4, 4.5, 5)

dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(helper_script)) {
  stop("Missing helper script: ", helper_script)
}
if (!file.exists(geno_file)) {
  stop("Missing genotype file: ", geno_file)
}
if (!file.exists(summary_file)) {
  stop(
    "Missing mrMLM summary file: ", summary_file, "\n",
    "Please place the summary file in inpute_file and name it exactly 'mrMLM结果汇总.txt'."
  )
}

as_num <- function(x) suppressWarnings(as.numeric(x))

required_cols <- c(
  "Trait ID",
  "Trait name",
  "Method",
  "RS#",
  "Chromosome",
  "Marker position (bp)",
  "QTN effect",
  "LOD score",
  "'-log10(P)'",
  "r2 (%)",
  "MAF",
  "Genotype for code 1",
  "Var_error",
  "Var_phen (total)"
)

message("Reading mrMLM summary file: ", summary_file)
raw <- fread(summary_file)
missing_cols <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0) {
  stop("Summary file is missing columns: ", paste(missing_cols, collapse = ", "))
}

raw[, `Trait ID` := as.character(`Trait ID`)]
raw[, `Trait name` := as.character(`Trait name`)]
raw[, Method := as.character(Method)]
raw[, `RS#` := as.character(`RS#`)]
raw[, Chromosome := as.character(Chromosome)]
raw[, `Marker position (bp)` := as_num(`Marker position (bp)`)]
raw[, `QTN effect` := as_num(`QTN effect`)]
raw[, `LOD score` := as_num(`LOD score`)]
raw[, `'-log10(P)'` := as_num(`'-log10(P)'`)]
raw[, `r2 (%)` := as_num(`r2 (%)`)]
raw[, MAF := as_num(MAF)]
raw[, `Genotype for code 1` := as.character(`Genotype for code 1`)]
raw[, Var_error := as_num(Var_error)]
raw[, `Var_phen (total)` := as_num(`Var_phen (total)`)]

raw <- raw[!is.na(`RS#`) & `RS#` != "" & is.finite(`'-log10(P)'`)]

clean_results <- function(dt) {
  dt <- copy(dt)
  setorder(dt, -`'-log10(P)'`, Chromosome, `Marker position (bp)`, `RS#`)
  unique(dt, by = "RS#")
}

clean_dt <- clean_results(raw)

summary_overview <- data.table(
  raw_rows = nrow(raw),
  unique_qtl_candidates = nrow(clean_dt),
  duplicated_rows_removed = nrow(raw) - nrow(clean_dt),
  n_traits = uniqueN(paste(clean_dt[["Trait ID"]], clean_dt[["Trait name"]], sep = "||")),
  n_methods = uniqueN(clean_dt$Method),
  max_log10P = if (nrow(clean_dt) > 0) max(clean_dt[["'-log10(P)'"]], na.rm = TRUE) else NA_real_,
  n_thr3 = sum(clean_dt[["'-log10(P)'"]] > 3, na.rm = TRUE),
  n_thr3_5 = sum(clean_dt[["'-log10(P)'"]] > 3.5, na.rm = TRUE),
  n_thr4 = sum(clean_dt[["'-log10(P)'"]] > 4, na.rm = TRUE),
  n_thr4_5 = sum(clean_dt[["'-log10(P)'"]] > 4.5, na.rm = TRUE),
  n_thr5 = sum(clean_dt[["'-log10(P)'"]] > 5, na.rm = TRUE)
)

clean_path <- file.path(out_root, "mrMLM_summary_clean.tsv")
fwrite(
  clean_dt[, .(
    Trait_ID = `Trait ID`,
    Trait_name = `Trait name`,
    Method = Method,
    SNP = `RS#`,
    Chromosome = Chromosome,
    Position = `Marker position (bp)`,
    QTN_effect = `QTN effect`,
    LOD_score = `LOD score`,
    LOG10P = `'-log10(P)'`,
    P = 10^(-`'-log10(P)'`),
    r2_pct = `r2 (%)`,
    MAF = MAF,
    Genotype_code1 = `Genotype for code 1`,
    Var_error = Var_error,
    Var_phen_total = `Var_phen (total)`
  )],
  file = clean_path,
  sep = "\t",
  quote = FALSE,
  na = ""
)

status <- system2(
  python_exe,
  args = c(
    helper_script,
    "--hmp", geno_file,
    "--results", clean_path,
    "--out-dir", out_root,
    "--thresholds", paste(thresholds, collapse = ","),
    "--method-filter", "ALL",
    "--flank-bp", as.character(flank_bp)
  )
)
if (status != 0) {
  stop("Feature extraction failed with exit code ", status)
}

threshold_path <- file.path(out_root, "GWAS_threshold_summary.tsv")
threshold_dt <- fread(threshold_path)
threshold_overview_path <- file.path(out_root, "threshold_overview.tsv")
fwrite(threshold_dt, threshold_overview_path, sep = "\t", quote = FALSE, na = "")

summary_overview_path <- file.path(out_root, "summary_overview.tsv")
fwrite(summary_overview, summary_overview_path, sep = "\t", quote = FALSE, na = "")

message("Processing complete.")
message("Summary file: ", summary_file)
message("Clean summary: ", clean_path)
message("Threshold overview: ", threshold_overview_path)
message("Summary overview: ", summary_overview_path)
message("Output root: ", out_root)
message("")
message("Threshold overview:")
for (i in seq_len(nrow(threshold_dt))) {
  message(
    "  >",
    threshold_dt$threshold[i],
    ": n_qtl_candidates = ",
    threshold_dt$n_qtl_candidates[i],
    ", n_region_markers = ",
    threshold_dt$n_region_markers[i],
    ", top_marker = ",
    threshold_dt$top_marker[i]
  )
}

message("")
message("Overall overview:")
message("  raw_rows = ", summary_overview$raw_rows[1])
message("  unique_qtl_candidates = ", summary_overview$unique_qtl_candidates[1])
message("  duplicated_rows_removed = ", summary_overview$duplicated_rows_removed[1])
message("  n_traits = ", summary_overview$n_traits[1])
message("  n_methods = ", summary_overview$n_methods[1])
