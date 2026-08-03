# Reassemble the per-model batch files for one (condition, replication) into the
# legacy layout that scripts/sim_group/plots_results_sims.R expects.
#
# The old driver saved do.call(rbind, results) where each element of `results`
# was a list of per-model summaries named by model id, so the plotting code does
#   foo_row <- sim_result[1, ]; foo_row[[id]]$model_performance
# (see scripts/sim_group/plot_utils.R). One legacy file holds one replication,
# hence the single-row rbind here.

source("sim/R/helpers.R")

cond_id <- as.integer(snakemake@wildcards[["cond_id"]])
rep_id <- as.integer(snakemake@wildcards[["rep"]])
output_file <- snakemake@output[["legacy"]]

config <- read_sim_config()
model_ids <- vapply(config$models, function(m) as.character(m$id), character(1))

batch_id <- batch_of_rep(config, rep_id)

summary_list <- lapply(model_ids, function(model_id) {
  batch <- readRDS(batch_path(config, cond_id, model_id, batch_id))
  batch[[as.character(rep_id)]] # NULL when that fit failed
})
names(summary_list) <- model_ids

ensure_dir(output_file)
saveRDS(do.call(rbind, list(summary_list)), output_file)
