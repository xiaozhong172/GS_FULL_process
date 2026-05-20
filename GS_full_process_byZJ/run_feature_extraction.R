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

out_dir <- feature_dir
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

hmp_file <- default_hmp_file
gff_file <- default_gff_file

if (!file.exists(hmp_file)) {
  stop("Missing genotype file: ", hmp_file)
}
if (!file.exists(gff_file)) {
  stop("Missing annotation file: ", gff_file)
}

cds_script <- file.path(script_dir, "extract_cds_hmp_matrix.py")
pca_script <- file.path(script_dir, "extract_pca_hmp_stream.py")

cds_prefix <- file.path(out_dir, "HN408_CDS_features")
pca_prefix <- file.path(out_dir, "HN408_PCA_95")

cat("1) Extracting CDS features...\n")
cds_out <- system2(
  python_exe,
  args = c(
    cds_script,
    "--hmp", hmp_file,
    "--gff", gff_file,
    "--out-prefix", cds_prefix,
    "--min-call-rate", "0",
    "--min-maf", "0",
    "--thin-every", "1"
  ),
  stdout = TRUE,
  stderr = TRUE
)
cds_status <- attr(cds_out, "status")
if (!is.null(cds_status) && cds_status != 0) {
  stop("CDS feature extraction failed with exit code ", cds_status)
}
cat(paste(cds_out, collapse = "\n"), "\n")

cat("2) Extracting PCA features...\n")
pca_out <- system2(
  python_exe,
  args = c(
    pca_script,
    "--hmp", hmp_file,
    "--out-prefix", pca_prefix,
    "--variance-cutoff", "0.95",
    "--block-size", "2000"
  ),
  stdout = TRUE,
  stderr = TRUE
)
pca_status <- attr(pca_out, "status")
if (!is.null(pca_status) && pca_status != 0) {
  stop("PCA feature extraction failed with exit code ", pca_status)
}
cat(paste(pca_out, collapse = "\n"), "\n")

pca_src <- file.path(out_dir, "HN408_PCA_95.pca95_features.tsv")
pca_dst <- file.path(out_dir, "PCA_95_features.tsv")
if (file.exists(pca_src)) {
  file.copy(pca_src, pca_dst, overwrite = TRUE)
}

pca_var_src <- file.path(out_dir, "HN408_PCA_95.pca_variance_profile.tsv")
pca_var_dst <- file.path(out_dir, "PCA_variance_profile.tsv")
if (file.exists(pca_var_src)) {
  file.copy(pca_var_src, pca_var_dst, overwrite = TRUE)
}

cat("Finished.\n")
cat("CDS output prefix: ", cds_prefix, "\n", sep = "")
cat("PCA output prefix: ", pca_prefix, "\n", sep = "")
