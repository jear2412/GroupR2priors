# Compile stan fits that will be used in simulation

library(cmdstanr)

compile_and_save <- function(file_name, save_name) {
  file <- file.path("stan/models", file_name)
  
  # Check if the file exists
  if (!file.exists(file)) {
    stop(paste("File does not exist:", file_name))
  }
  
  # Compile and save the model
  # No cpp_options: `stan_threads = FALSE` still defines STAN_THREADS for
  # CmdStan's makefile and forces a main_threads.o build. See sim/R/compile_model.R.
  mod <- cmdstan_model(stan_file = file,
                       dir = "stan/compiled",
                       force_recompile = FALSE)
  
  #saveRDS(mod, file.path("stan/compiled", save_name))
  
  # Remove the unix created file
  #file.remove(file.path("stan/models", sub("\\.stan$", "", file_name)))
}


# List of model files and corresponding save names
models <- list(
  "betaprime.stan" = "betaprime",
  "betaprime_hier.stan" = "betaprimehier",
  "dirichletlaplace.stan" = "dirichletlaplace",
  "dirichletlaplace_omega.stan" = "dirichletlaplaceomega",
  "gaussians.stan" = "gaussians",
  "gaussians_omega.stan" = "gaussiansomega",
  "horseshoe.stan" = "horseshoe",
  "horseshoe_omega.stan" = "horseshoeomega",
  "normalgamma.stan" = "normalgamma",
  "normalgamma_omega.stan" = "normalgammaomega",
  "R2D2.stan" = "r2d2",
  "R2D2_omega.stan" = "r2d2omega",
  "logitR2.stan" = "logitr2",
  "logitR2_fullbayes.stan" = "logitr2fullbayes", 
  "logitR2_fullbayesmucor.stan" = "logitr2fullbayesmucor", 
  "logitR2_fullbayessigma.stan" = "logitr2fullbayessigma", 
  "logitR2_omega.stan" = "logitr2omega",
  "rhorseshoe.stan" = "rhorseshoe",
  "rhorseshoe_omega.stan" = "rhorseshoeomega",
  "R2D2_grouped.stan" = "r2d2grouped",
  "groupr2_dk.stan" = "r2d2groupeddk",
  "gigg.stan" = "gigg",
  "gigg_hier.stan" = "gigghier"
)


# Loop over the models and compile/save them
lapply(names(models), function(model_file) {
  tryCatch({ compile_and_save(model_file, models[[model_file]])
  }, error = function(e) {
    message("Error encountered: ", e$message)
    })
})
