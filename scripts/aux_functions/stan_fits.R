
# Helper function to create the common data list
create_data_list <- function(params, additional_params = list()) {
  N <- params$n
  p <- params$p
  X <- params$X
  y <- params$y
  Ntest <- params$ntest
  Xtest <- params$Xtest
  ytest <- params$ytest
  scale_sigma <- sd(y)
  
  # Base data list
  dat <- list(
    N = N,
    p = p + 1,
    X = cbind(rep(1, N), X),
    y = as.numeric(y),
    Ntest = Ntest,
    Xtest = cbind(rep(1, Ntest), Xtest),
    ytest = as.numeric(ytest),
    scale_sigma = scale_sigma,
    prior_only = params$prior_only
  )
  
  # Add additional parameters
  dat <- modifyList(dat, additional_params)
  
  return(dat)
}

# Helper function to perform the sampling and error handling
run_fit <- function(mod, dat, params){
  
  fit <- try(
    mod$sample(
      data = dat,
      seed = params$seed,
      refresh = 500,
      chains = params$nchains,
      # cmdstanr defaults this to getOption("mc.cores", 1), i.e. chains run
      # sequentially. The pipeline sets it from Snakemake's `threads`; callers
      # that leave it unset (cond_sim()) keep the old one-at-a-time behaviour.
      parallel_chains = if (is.null(params$parallel_chains)) 1L else as.integer(params$parallel_chains),
      iter_warmup = params$iter_warmup,
      iter_sampling = params$iter_sample,
      adapt_delta = params$adapt_delta 
      #init = params$init , 
    ),
    silent = FALSE
  )
  
  # TODO: Improve this
  if (is(fit, "try-error")) {
    fit.error <- TRUE
    fit <- NULL
  } else {
    fit.error <- fit$return_codes()  
  }
  
  if(sum(fit.error) == length(fit.error)) {
    #In case there is an error
    return(list(fit.error= TRUE))
  }else{
    return(list(fit= fit, 
                fit.error= FALSE))
  }
  
}



# Generic function to prepare data and call the fitting function
fit_model <- function(model_path, params, additional_params = list()) {
  
  file_model <- file.path("stan/models", paste0(model_path, ".stan"))
  #file_compiled <- file.path("stan/compiled", model_path)
  
  # Check if the file exists
  #if (!file.exists(file_model)) {
  #  stop(paste("Can not fit. File does not exist:", file))
  #}
  
  
  # Read the model 
  # No cpp_options: `stan_threads = FALSE` still defines STAN_THREADS for
  # CmdStan's makefile and forces a main_threads.o build. See sim/R/compile_model.R.
  mod <- cmdstan_model(stan_file = file_model,
                       #exe_file = file_compiled,
                       dir = "stan/compiled",
                       force_recompile = FALSE)
  
  
  #mod <- readRDS(model_path)
  
  # All models use the same data template.You might add new data that
  # is specific to the fit.
  
  dat <- create_data_list(params, additional_params)
  
  run_fit(mod, dat, params)
  
}




#-- Fit specific information ----

betaprimefit <- function(params){
  mod <- "betaprime"
  additional_params <- list(a = params$a, b = params$b)
  fit_model(mod, params, additional_params)
}

betaprime_hierfit <- function(params){
  mod <- "betaprime_hier"
  additional_params <- list(a = params$a, b = params$b)
  fit_model(mod, params, additional_params)
}


#-- Dirichlet Laplace

dirichletlaplacefit <- function(params){
  #fit-specific params
  mod <-  "dirichletlaplace"
  additional_params <- list(alpha = params$alpha)
  fit_model(mod, params, additional_params)
  
}

#-- Dirichlet Laplace Omega


dirichletlaplace_omegafit <- function(params){
  #fit-specific params
  mod <-  "dirichletlaplace_omega"
  alpha =  params$alpha
  Omega = params$Omega
  
  additional_params <- list(alpha = params$alpha, 
                            Omega = Omega)
  
  fit_model(mod, params, additional_params)
  
}


#-- Gaussians
gaussiansfit <- function(params){
  #fit-specific params
  mod <-  "gaussians"
  extra_scale = params$extra_scale
  
  additional_params <- list(extra_scale = extra_scale)
  
  fit_model(mod, params, additional_params)
 
}

#--- Gaussians Omega
gaussians_omegafit <- function(params){
  
  mod <- "gaussians_omega"
 
  Omega = params$Omega
  g = params$g
  
  additional_params <- list(g = g, 
                            Omega = Omega)
  
  fit_model(mod, params, additional_params)
  
}

#--- GIGG 
giggfit <- function(params){
  #file <- file.path("stan", "R2D2.stan")
  #mod <- cmdstan_model(file)
  mod <-  "gigg"
  
  #fit-specific params
  ag =  params$ag
  bg =  params$bg
  pg = params$pg
  G = params$groups_n
  
  additional_params <- list(ag = ag,
                            bg = bg, 
                            pg = pg, 
                            G = G)
  
  fit_model(mod, params, additional_params)
  
  
}

gigg_hierfit <- function(params){
  #file <- file.path("stan", "R2D2.stan")
  #mod <- cmdstan_model(file)
  mod <-  "gigg_hier"
  
  
  #fit-specific params
  bg = params$bg
  pg = params$pg
  G = params$groups_n
  
  additional_params <- list(bg =bg,
                            pg = pg,
                            G = G)
  fit_model(mod, params, additional_params)
  
  
}

#-- logitr2d2
logitr2fit <- function(params){
  mod_dir <- ""
  flag <- params$method
  
  # Determine model and additional parameters based on method
  additional_params <- switch(flag,
                              "full_bayes_mu_sigma" = {
                                list(mod = paste0(mod_dir, "logitR2_fullbayes"), 
                                     additional = list(eta = params$eta))
                              },
                              "full_bayes_mu_cor" = {
                                list(mod = paste0(mod_dir, "logitR2_fullbayesmucor"), 
                                     additional = list(eta = params$eta))
                              },
                              "full_bayes_sigma" = {
                                list(mod = paste0(mod_dir, "logitR2_fullbayessigma"), 
                                     additional = list( mu_logitphi = params$mu_logitphi,
                                                        eta = params$eta))
                              },
                              "kl_divergence" = {
                                list(mod = paste0(mod_dir, "logitR2"), 
                                     additional = list(mu_logitphi = params$mu_logitphi, 
                                                       chol_sigma_logitphi = params$chol_sigma_logitphi))
                              },
                              "kl_divergence_scales" = {
                                list(mod = paste0(mod_dir, "logitR2"), 
                                     additional = list(mu_logitphi = params$mu_logitphi, 
                                                       chol_sigma_logitphi = params$chol_sigma_logitphi))
                              },
                              "user_specified" = {
                                list(mod = paste0(mod_dir, "logitR2"), 
                                     additional = list(mu_logitphi = params$mu_logitphi, 
                                                       chol_sigma_logitphi = params$chol_sigma_logitphi))
                              },
                              stop("Invalid inference method specified in `params$method`")
  )
  
  # Extract common parameters
  R2_mean <- params$R2_mean
  R2_prec <- params$R2_prec
  
  # Fit the model
  fit_model(
    model_path = additional_params$mod,
    params = params,
    additional_params = c(additional_params$additional, 
                          list(R2_mean = R2_mean, 
                               R2_prec = R2_prec))
  )
}



logitr2_omegafit <- function(params){
  mod <-  "logitR2_omega"
  
  R2_mean=  params$R2_mean
  R2_prec=  params$R2_prec
  mu_logitphi = params$mu_logitphi
  sqcov_logiphi= params$sqcov_logiphi
  
  Omega = params$Omega
  
  additional_params <- list(R2_mean = R2_mean, 
                            R2_prec = R2_prec, 
                            mu_logitphi = mu_logitphi,
                            sqcov_logiphi = sqcov_logiphi, 
                            Omega = Omega)
  
  fit_model(mod, params, additional_params)
  
}

#-- Horseshoe
horseshoefit <- function(params){
  
  mod <-  "horseshoe"
  
  additional_params <- list()
  
  fit_model(mod, params, additional_params)
  
}

#-- Horseshoe Omega
horseshoe_omegafit <- function(params){
  
  mod <-  "horseshoe_omega"
  Omega= params$Omega
  
  additional_params <- list(Omega = Omega)
  fit_model(mod, params, additional_params)
  
}

#-- R2D2
r2d2fit <- function(params){
  mod <-  "R2D2"
  
  #fit-specific params
  R2_mean=  params$R2_mean
  R2_prec=  params$R2_prec
  R2_alpha = params$R2_alpha
  
  
  additional_params <- list(R2_mean = R2_mean, 
                            R2_prec = R2_prec, 
                            R2_alpha = R2_alpha)
  
  fit_model(mod, params, additional_params)
  
  
}

r2d2_omegafit <- function(params){
  mod <-  "R2D2_omega"
  
  #fit-specific params
  R2_mean=  params$R2_mean
  R2_prec=  params$R2_prec
  R2_alpha = params$R2_alpha
  
  Omega= params$Omega
  
  #fit-specific params

  additional_params <- list(R2_mean = R2_mean, 
                            R2_prec = R2_prec, 
                            R2_alpha = R2_alpha,
                            Omega = Omega)
  
  fit_model(mod, params, additional_params)
  
  
  
}


#--- R2D2 grouped
r2d2_groupedfit <- function(params){
  mod <-  "R2D2_grouped"
  
  #fit-specific params
  R2_mean=  params$R2_mean
  R2_prec=  params$R2_prec
  R2_alpha_groups = params$R2_alpha_groups
  R2_per_group_alphas = params$R2_per_group_alphas
  G= params$groups_n
  pg= params$group_ps
  
  
  additional_params <- list(R2_mean = R2_mean, 
                            R2_prec = R2_prec, 
                            R2_alpha_groups = R2_alpha_groups,
                            R2_per_group_alphas = R2_per_group_alphas, 
                            G = G, 
                            pg = pg)
  
  fit_model(mod, params, additional_params)
  
}



#-- Regularized Horseshoe
rhorseshoefit <- function(params){
  
  mod <-  "rhorseshoe"
 
  
  hs_df =  params$hs_df
  hs_df_global = params$hs_df_global
  hs_df_slab = params$hs_df_slab
  hs_scale_slab = params$hs_scale_slab
  p0 = params$p0

  additional_params <- list( hs_df = hs_df, 
                             hs_df_global = hs_df_global,
                             hs_df_slab = hs_df_slab, 
                             hs_scale_slab = hs_scale_slab, 
                             p0 = p0)

  fit_model(mod, params, additional_params)
  
  
}

#-- Regularized Horseshoe Omega
rhorseshoe_omegafit <- function(params){
  
  mod <-  "rhorseshoe_omega"
 
  Omega= params$Omega
  
  hs_df =  params$hs_df
  hs_df_global = params$hs_df_global
  hs_df_slab = params$hs_df_slab
  hs_scale_slab = params$hs_scale_slab
  p0 = params$p0

  additional_params <- list( hs_df = hs_df, 
                             hs_df_global = hs_df_global,
                             hs_df_slab = hs_df_slab, 
                             hs_scale_slab = hs_scale_slab, 
                             p0 = p0, 
                             Omega = Omega)
  
  fit_model(mod, params, additional_params)
  
  
}


#-- Normal Gamma
normalgammafit <- function(params){
  mod <-  "normalgamma"
  
  p <- params$p
  M <- 2*0.5*sqrt(log(2))*p
  M <- sqrt(p/2)
  additional_params <- list( M = M)
  
  fit_model(mod, params, additional_params)
  
}

#-- Normal Gamma Omega
normalgamma_omegafit <- function(params){
 
  mod <-  "normalgamma_omega"

  p <- params$p
  M <- 2*0.5*sqrt(log(2))*p
  Omega= params$Omega
  
  additional_params <- list(M = M, 
                            Omega = Omega)
  
  fit_model(mod, params, additional_params)
}



