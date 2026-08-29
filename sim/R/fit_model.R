# Fit ONE model over a batch of replications for one simulation condition.
#
# This is the per-model half of cond_sim() (scripts/aux_functions/all_auxfunctions.R),
# split out so that models are independent: re-running or adding a model touches
# only its own output files. cond_sim()/dataset_cond_sim() are left untouched so
# the original driver keeps working.
#
# The batch loop is the batching mechanism: config$batch_size reps per job, so
# the cluster sees fewer, longer jobs.

library(cmdstanr)
library(posterior)
library(dplyr)
library(tibble)
library(mvtnorm)
library(Matrix)
library(gtools)
library(LaplacesDemon)
library(ppcor)

source("sim/R/helpers.R")
source("scripts/aux_functions/all_auxfunctions.R")
source("scripts/aux_functions/coef_functions.R")
source("scripts/aux_functions/cov_functions.R")
source("scripts/aux_functions/dgp_functions.R")
source("scripts/aux_functions/summary_functions.R")
source("scripts/aux_functions/fit_params.R")
source("scripts/aux_functions/fit_params_data.R")
source("scripts/aux_functions/stan_fits.R")
source("scripts/aux_functions/R2_alpha_gen.R")

cond_id <- as.integer(snakemake@wildcards[["cond_id"]])
model_id <- snakemake@wildcards[["model_id"]]
batch_id <- as.integer(snakemake@wildcards[["batch"]])
reps <- as.integer(unlist(snakemake@params[["reps"]]))
sampling <- snakemake@params[["mcmc"]]
output_file <- snakemake@output[["result"]]

config <- read_sim_config()
spec <- find_by_id(config$simulations, cond_id)
model_spec <- find_by_id(config$models, model_id)

sim_cond <- sim_cond_from_spec(spec)

# Condition-dependent hyperparameters (e.g. GIGG's a_g = 1/n, G = Gs).
fits_params <- get_sim_fit_params_data(
  fit_params = model_grid(list(model_spec), sim_cond = sim_cond),
  sim_cond = sim_cond
)

fit_options <- list(
  nchains = as.integer(sampling$nchains),
  # One CmdStan process per chain, capped by the CPUs the rule asked for
  # (resources.fit_threads, kept in sync with mcmc.nchains).
  parallel_chains = min(as.integer(sampling$nchains), as.integer(snakemake@threads)),
  iter_warmup = as.integer(sampling$iter_warmup),
  iter_sample = as.integer(sampling$iter_sample),
  adapt_delta = as.numeric(sampling$adapt_delta),
  prior_only = as.integer(sampling$prior_only)
)

results <- vector("list", length(reps))
names(results) <- as.character(reps)

# The datasets come in one file per condition, holding every rep, so this reads
# the whole condition even when the batch covers only some of its reps.
datasets <- readRDS(dataset_path(config, cond_id))

missing <- setdiff(as.character(reps), names(datasets))
if (length(missing) > 0) {
  stop("Condition ", cond_id, " has no dataset for rep(s) ",
       paste(missing, collapse = ", "), call. = FALSE)
}

for (rep_id in reps) {
  message("--- ", model_spec$id, " | condition ", cond_id, " | rep ", rep_id, " ---")

  dgp_list <- datasets[[as.character(rep_id)]]

  results[[as.character(rep_id)]] <- tryCatch(
    {
      # Data-dependent hyperparameters (e.g. the Dirichlet concentration
      # vectors, the regularized horseshoe's p0).
      fit_mcmc_params <- make_fit_params(
        fits_params$names_list[1],
        fits_params$fit_params[[1]],
        dgp_list
      )

      params_list <- c(
        dgp_list,
        fit_mcmc_params,
        fit_options,
        list(seed = sampler_seed(config, cond_id, rep_id))
      )

      fitfn <- get(paste0(fits_params$fits_list[1], "fit"))
      fit <- fitfn(params_list)

      if (isTRUE(fit$fit.error)) {
        stop("sampler returned an error for all chains", call. = FALSE)
      }

      fit_summary(list(
        fit = fit$fit,
        real_theta = dgp_list$real_theta,
        standat = params_list,
        voi = config$smqoi$voi,
        moi = unlist(config$smqoi$moi),
        probsoi = unlist(config$smqoi$probsoi),
        proj_pred_flag = sim_cond$proj_pred_flag,
        seed = params_list$seed
      ))
    },
    error = function(e) {
      warning(
        "fit failed for ", model_id, " (condition ", cond_id, ", rep ", rep_id,
        "): ", conditionMessage(e),
        call. = FALSE
      )
      # NULL is exactly what cond_sim() leaves behind on failure, and what the
      # downstream readers already guard against.
      NULL
    }
  )
}

ensure_dir(output_file)
saveRDS(results, output_file)
