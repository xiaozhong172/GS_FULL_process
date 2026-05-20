if (!exists("script_dir", inherits = FALSE)) {
  stop("script_dir must be defined before sourcing gs_common.R")
}

workflow_dir <- normalizePath(script_dir, winslash = "/", mustWork = FALSE)
local_paths_file <- file.path(workflow_dir, "local_paths.R")
if (!file.exists(local_paths_file)) {
  stop(
    "Missing manual path config: ", local_paths_file, "\n",
    "Please create local_paths.R and set rscript_exe and python_exe manually."
  )
}

path_env <- new.env(parent = baseenv())
source(local_paths_file, local = path_env)

required_path_vars <- c("rscript_exe", "python_exe")
missing_vars <- required_path_vars[!vapply(required_path_vars, function(nm) exists(nm, envir = path_env, inherits = FALSE), logical(1))]
if (length(missing_vars) > 0) {
  stop("local_paths.R must define: ", paste(missing_vars, collapse = ", "))
}

rscript_exe <- path_env$rscript_exe
python_exe <- path_env$python_exe

input_dir <- file.path(workflow_dir, "inpute_file")
result_dir <- file.path(workflow_dir, "result")
feature_dir <- file.path(result_dir, "Feature_sets")
publication_dir <- file.path(result_dir, "Publication")
gs_cv_dir <- file.path(result_dir, "GS_7model_CV")
gwas_feature_dir <- file.path(feature_dir, "mrMLM_summary_file_combined_90kb")

default_trait_file <- file.path(input_dir, "trait.txt")
default_hmp_file <- file.path(input_dir, "HN408hmp_data.txt")
default_gff_file <- file.path(input_dir, "glyma.Wm82.gnm4.ann1.T8TQ.gene_models_main.gff3")
default_blup_file <- file.path(result_dir, "ZJ_blup.tsv")
default_mrmlm_summary_file <- file.path(input_dir, "mrMLM\u7ed3\u679c\u6c47\u603b.txt")
mrmlm_result_dir <- input_dir

if (!dir.exists(input_dir)) {
  stop("Missing input directory: ", input_dir)
}
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

feature_levels <- c(
  "CDS",
  "PCA",
  "GWAS_thr3",
  "GWAS_thr3_5",
  "GWAS_thr4",
  "GWAS_thr4_5",
  "GWAS_thr5"
)

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

first_existing <- function(paths, label = "file") {
  for (path in paths) {
    if (file.exists(path)) {
      return(path)
    }
  }
  stop("Could not find any existing ", label, " among: ", paste(paths, collapse = ", "))
}

standard_feature_sets <- function() {
  list(
    CDS = file.path(feature_dir, "HN408_CDS_features.cds_matrix.tsv"),
    PCA = first_existing(
      c(
        file.path(feature_dir, "PCA_95_features.tsv"),
        file.path(feature_dir, "HN408_PCA_95.pca95_features.tsv")
      ),
      label = "PCA feature file"
    ),
    GWAS_thr3 = file.path(gwas_feature_dir, "GWAS_thr3_features.tsv"),
    GWAS_thr3_5 = file.path(gwas_feature_dir, "GWAS_thr3_5_features.tsv"),
    GWAS_thr4 = file.path(gwas_feature_dir, "GWAS_thr4_features.tsv"),
    GWAS_thr4_5 = file.path(gwas_feature_dir, "GWAS_thr4_5_features.tsv"),
    GWAS_thr5 = file.path(gwas_feature_dir, "GWAS_thr5_features.tsv")
  )
}
