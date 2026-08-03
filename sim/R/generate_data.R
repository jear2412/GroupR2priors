# Generate the datasets for EVERY (condition, replication) of the study.
#
# This runs as a single Snakemake job: the loop below is what would otherwise be
# one job per dataset, which is not worth the submission overhead. Output is one
# file per condition, holding that condition's reps in a list named by rep (the
# same shape as the per-model result files). Each dataset is produced once and
# shared by every model, so all priors are compared on identical data.

library(mvtnorm)
library(Matrix)
library(gtools)
library(LaplacesDemon)

source("sim/R/helpers.R")
source("scripts/aux_functions/all_auxfunctions.R")
source("scripts/aux_functions/coef_functions.R")
source("scripts/aux_functions/cov_functions.R")
source("scripts/aux_functions/dgp_functions.R")

declared <- unlist(snakemake@output[["datasets"]])

config <- read_sim_config()
reps <- seq_len(as.integer(config$sim_reps))

written <- character(0)

for (spec in config$simulations) {
  cond_id <- as.integer(spec$id)
  sim_cond <- sim_cond_from_spec(spec)

  datasets <- vector("list", length(reps))
  names(datasets) <- as.character(reps)

  for (rep_id in reps) {
    message("--- data | condition ", cond_id, " | rep ", rep_id, " ---")

    # Seeded per cell, so a single dataset is still reproducible in isolation.
    sim_cond$seed <- data_seed(config, cond_id, rep_id)

    set.seed(sim_cond$seed)
    dgp_list <- make_dgp(list(sim_cond = sim_cond))

    # Carry the provenance along so downstream scripts need not re-derive it.
    dgp_list$cond_id <- cond_id
    dgp_list$rep_id <- rep_id

    datasets[[as.character(rep_id)]] <- dgp_list
  }

  output_file <- dataset_path(config, cond_id)
  ensure_dir(output_file)
  saveRDS(datasets, output_file)

  # Only one condition's reps are in memory at a time; free before the next.
  rm(datasets)
  gc()

  written <- c(written, output_file)
}

# dataset_path() mirrors the pattern the Snakefile expands DATASETS with. Fail
# here, naming the file, rather than leaving Snakemake to report a missing output
# if the two ever drift apart.
missing <- setdiff(declared, written)
if (length(missing) > 0) {
  stop("Declared dataset(s) not written: ", paste(missing, collapse = ", "),
       call. = FALSE)
}
