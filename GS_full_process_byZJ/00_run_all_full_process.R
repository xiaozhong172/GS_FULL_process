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
if (!file.exists(rscript_exe)) {
  stop("Configured Rscript path does not exist: ", rscript_exe)
}

steps <- c(
  "01_calculate_blup.R",
  "run_feature_extraction.R",
  "process_mrMLM_summary_file.R",
  "GS_code.R",
  "make_publication_summary_7sets.R",
  "make_gs_metric_visuals.R"
)

for (step in steps) {
  step_path <- file.path(script_dir, step)
  if (!file.exists(step_path)) {
    stop("Missing script: ", step_path)
  }
  message("\n=== Running: ", step, " ===")
  status <- system2(rscript_exe, args = step_path)
  if (!identical(status, 0L)) {
    stop("Step failed: ", step, " (exit code ", status, ")")
  }
}

message("\nAll full-process steps completed.")
