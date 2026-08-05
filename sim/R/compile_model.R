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

# No cpp_options: CmdStan's makefile tests `ifdef STAN_THREADS`, so passing
# stan_threads = FALSE still *defines* it and switches the build to
# src/cmdstan/main_threads.o, which the shared read-only CmdStan install does
# not ship. Omitting it leaves STAN_THREADS undefined and reuses main.o.
model <- cmdstan_model(
  stan_file = stan_file,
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
