rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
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

trait_file <- default_trait_file
out_file <- default_blup_file
report_file <- file.path(result_dir, "ZJ_blup_report.txt")

if (!file.exists(trait_file)) {
  stop("Missing trait file: ", trait_file)
}

canonical <- function(x) {
  tolower(gsub("[^a-z0-9]+", "", trimws(x)))
}

pick_col <- function(nms, candidates) {
  canon <- canonical(nms)
  for (cand in candidates) {
    idx <- which(canon == canonical(cand))
    if (length(idx) > 0) {
      return(idx[1])
    }
  }
  NA_integer_
}

raw <- fread(trait_file, header = TRUE, sep = "\t", check.names = FALSE, data.table = FALSE, encoding = "UTF-8")
if (ncol(raw) < 2) {
  stop("Trait file must contain at least two columns.")
}

geno_idx <- pick_col(names(raw), c("genotype", "sample_id", "sampleid", "taxa", "id"))
env_idx <- pick_col(names(raw), c("env", "environment", "location", "site", "year"))
trait_idx <- pick_col(names(raw), c("trait", "value", "phenotype", "score"))

is_long_format <- !is.na(geno_idx) && !is.na(env_idx) && !is.na(trait_idx)

if (is_long_format) {
  dat <- raw[, c(geno_idx, env_idx, trait_idx)]
  names(dat) <- c("genotype", "env", "trait")
  input_format <- "long"
} else {
  names(raw)[1] <- "genotype"
  dat <- melt(
    as.data.table(raw),
    id.vars = "genotype",
    variable.name = "env",
    value.name = "trait"
  )
  dat <- as.data.frame(dat)
  input_format <- "wide"
}

dat$genotype <- trimws(as.character(dat$genotype))
dat$env <- trimws(as.character(dat$env))
dat$trait <- suppressWarnings(as.numeric(dat$trait))
dat <- dat[!is.na(dat$genotype) & dat$genotype != "" & !is.na(dat$env) & dat$env != "" & !is.na(dat$trait), ]

dat <- as.data.table(dat)
dat <- dat[, .(trait = mean(trait, na.rm = TRUE)), by = .(genotype, env)]
dat <- dat[order(genotype, env)]

if (nrow(dat) == 0) {
  stop("No valid phenotype records remain after cleaning.")
}

fit <- lmer(
  trait ~ 1 + (1 | genotype) + (1 | env),
  data = dat,
  REML = TRUE,
  control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
)

fe <- unname(fixef(fit)[1])
geno_re <- as.data.frame(ranef(fit)$genotype)
geno_re$genotype <- rownames(ranef(fit)$genotype)
names(geno_re)[1] <- "geno_u"

obs_summary <- dat[, .(
  n_obs = .N,
  mean_trait = mean(trait, na.rm = TRUE)
), by = genotype]

blup_df <- merge(obs_summary, geno_re[, c("genotype", "geno_u")], by = "genotype", all.x = TRUE, sort = FALSE)
blup_df$intercept <- fe
blup_df$blup <- blup_df$intercept + blup_df$geno_u
blup_df <- blup_df[order(blup_df$genotype), c("genotype", "n_obs", "mean_trait", "geno_u", "intercept", "blup")]

fwrite(blup_df, out_file, sep = "\t", quote = FALSE, na = "")

report_lines <- c(
  paste0("input=", trait_file),
  paste0("input_format=", input_format),
  paste0("raw_rows=", nrow(raw)),
  paste0("rows_after_cleaning=", nrow(dat)),
  paste0("genotypes=", uniqueN(dat$genotype)),
  paste0("env_levels=", uniqueN(dat$env)),
  paste0("formula=trait ~ 1 + (1 | genotype) + (1 | env)"),
  paste0("singular_fit=", isSingular(fit, tol = 1e-04)),
  "",
  "Variance components:",
  capture.output(print(as.data.frame(VarCorr(fit)), row.names = FALSE)),
  "",
  "Model summary:",
  capture.output(summary(fit))
)
writeLines(report_lines, report_file, useBytes = TRUE)

message("BLUP calculation complete.")
message("Output table: ", out_file)
message("Report: ", report_file)
message("Input format: ", input_format)
message("Rows after cleaning: ", nrow(dat))
message("Genotypes: ", uniqueN(dat$genotype))
message("Environment levels: ", uniqueN(dat$env))
