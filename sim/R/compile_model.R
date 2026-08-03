# Compile one Stan model and drop a stamp file.
#
# Keyed on the Stan file, not on model_id: several model ids share one .stan
# file, and a per-model rule would race on the same executable.
#
# The executable itself is cached in stan/compiled/ (where stan_fits.R's
# fit_model() also looks), so interactive use and the pipeline share one build.

library(cmdstanr)

source("sim/R/helpers.R")

stan_file <- snakemake@input[["stan_file"]]
output_file <- snakemake@output[["stamp"]]

dir.create("stan/compiled", recursive = TRUE, showWarnings = FALSE)

model <- cmdstan_model(
  stan_file = stan_file,
  cpp_options = list(stan_threads = FALSE),
  dir = "stan/compiled",
  force_recompile = FALSE
)

ensure_dir(output_file)
saveRDS(
  list(
    stan_file = normalizePath(stan_file),
    exe_file = model$exe_file(),
    compiled_at = Sys.time()
  ),
  output_file
)
