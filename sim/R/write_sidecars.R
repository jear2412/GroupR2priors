# Write the three sidecar files that scripts/sim_group/plots_results_sims.R
# reads from results/group_r2/n_{n}_p_{p}/ before it touches any result file:
#   *_sim_conds.txt   the condition table, indexed by the `id` column
#   *_mcmc_lists.rds  the model grid (used for ids_list / names_list)
#   *_sim_setup.rds   the run settings

source("sim/R/helpers.R")

dims <- snakemake@wildcards[["dims"]] # "{n}_p_{p}"
out_conds <- snakemake@output[["conds"]]
out_mcmc <- snakemake@output[["mcmc"]]
out_setup <- snakemake@output[["setup"]]

config <- read_sim_config()

parts <- strsplit(dims, "_p_", fixed = TRUE)[[1]]
n_value <- as.integer(parts[1])
p_value <- as.integer(parts[2])

# Only the conditions belonging to this (n, p) block.
specs <- Filter(
  function(s) as.integer(s$n) == n_value && as.integer(s$p) == p_value,
  config$simulations
)
if (length(specs) == 0) {
  stop("No simulation conditions with n = ", n_value, " and p = ", p_value, call. = FALSE)
}

# Column order as produced by the original driver's
# expand.grid(...) |> mutate(Gs = p / G_size) |> add_column(id, .before = 1).
cond_cols <- c(
  "id", "n", "ntest", "p", "rho_in", "rho_out", "nu", "type", "alpha",
  "R2", "dgp", "gencoef_function", "proj_pred_flag", "Gs"
)

sim_conds <- do.call(rbind, lapply(specs, function(s) {
  row <- sim_cond_from_spec(s)
  missing <- setdiff(cond_cols, names(row))
  if (length(missing) > 0) {
    stop("Condition ", s$id, " is missing field(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  row[, cond_cols, drop = FALSE]
}))
rownames(sim_conds) <- seq_len(nrow(sim_conds))

ensure_dir(out_conds)
write.table(sim_conds, file = out_conds, row.names = TRUE, col.names = TRUE)

# The model grid, in the create_fit_params() shape the plotting code expects
# (it reads $id and $mcmc_name off each element). Condition-dependent
# hyperparameters are resolved against the first condition of this (n, p) block;
# every condition in a block shares n, p and Gs, so the values are the same.
saveRDS(model_grid(config$models, sim_cond = sim_conds[1, , drop = FALSE]),
        file = out_mcmc)

sim_setup <- list(
  # One replication per legacy file (each rep gets its own arrayid_* folder),
  # which is what the plotting code assumes.
  nsims = 1,
  sim_reps = as.integer(config$sim_reps),
  batch_size = as.integer(config$batch_size),
  nchains = as.integer(config$mcmc$nchains),
  iter_warmup = as.integer(config$mcmc$iter_warmup),
  iter_sample = as.integer(config$mcmc$iter_sample),
  adapt_delta = as.numeric(config$mcmc$adapt_delta),
  prior_only = as.integer(config$mcmc$prior_only),
  ncores_simulation = 1,
  global_seed = as.integer(config$seed),
  smqoi = list(
    voi = config$smqoi$voi,
    moi = unlist(config$smqoi$moi),
    probsoi = unlist(config$smqoi$probsoi)
  ),
  exp_name = paste0("n_", n_value, "_p_", p_value),
  cmdstan_path = tryCatch(cmdstanr::cmdstan_path(), error = function(e) NA_character_),
  extra_cond = NULL
)

saveRDS(sim_setup, file = out_setup)
