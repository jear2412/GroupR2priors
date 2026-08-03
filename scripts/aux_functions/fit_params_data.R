# Script to initialize the mcmc parameters for a given model

# Some hyperparameters might depend on the dimension of the regression coefficient for instance
# In general we construct the mcmc parameters and then possibly modify them in the fit_params.R script
# sim_cond: simulation condition
# extra_params handles special cases 

#---- General Helper Functions ----

# Helper function to validate required parameters
validate_params <- function(params, required_params) {
  missing_params <- setdiff(required_params, names(params))
  if (length(missing_params) > 0) {
    stop(paste("Missing parameters:", paste(missing_params, 
                                            collapse = ", ")))
  }
}

# Helper function to generate R2 prior fit parameters
generate_r2_fit_params <- function(extra_params) {
  validate_params(extra_params, c("R2_mean", 
                                  "R2_prec", 
                                  "gen_R2_alpha_function", 
                                  "api"))
  
  list(
    R2_mean = extra_params$R2_mean,
    R2_prec = extra_params$R2_prec,
    gen_R2_alpha_function = extra_params$gen_R2_alpha_function,
    gen_R2_alpha_params = list(api = extra_params$api)
  )
}

# ---- Main Functions ----
 
# Retrieve the fit parameters based on the name
get_fit_params <- function(name, sim_cond, extra_params) {
  fit_params_function <- paste0("get_", name, "_fit_params")
  if (!exists(fit_params_function)) {
    stop(paste0("Fit parameter function ", fit_params_function, " does not exist"))
  }
  get(fit_params_function)(sim_cond, extra_params)
}


# Important function
get_sim_fit_params_data <- function( fit_params,
                                     sim_cond
){
  
  # Constructor
  # fit_params: list that contains: ids of the models, names of which models will be used, names of the fits,
  # R2_alpha_function: how to generate the concentration vector of the R2D2 prior
  # sim_cond: extract important information from the simulation condition, if needed
  ids_list <- sapply(fit_params, function(x) x$id)
  fit_params_list <- lapply(fit_params, function(x) get_fit_params(name = x$mcmc_name,
                                                                   sim_cond = sim_cond,
                                                                   extra_params = x$extra_params))
  names_list <- sapply(fit_params, function(x) x$mcmc_name)
  fits_list <- sapply(fit_params, function(x) x$fit)
  
  names(fit_params_list) <- paste0("fit_params_", names_list)
  
  #Used in simulation script
  fits_params <-  list(ids_list=ids_list,
                       nfits=length(ids_list),
                       names_list = names_list,
                       nnames = length(names_list),
                       fits_list= fits_list,
                       fit_params= fit_params_list)
  
  
  return(fits_params)
  
}

# ---- Specific Fit Parameter Functions ----

# Beta Prime ----
get_betaprime_fit_params <- function(sim_cond, extra_params){
  
  a <-   extra_params$a
  b <-   extra_params$b
  fit_params <- list(a= a, 
                     b= b)
  return(fit_params)
}


# Beta Prime hierarchical ----
get_betaprime_hier_fit_params <- function(sim_cond, extra_params){
  # A hierarchical prior is set for a
  b <-   extra_params$b
  fit_params <- list(b= b)
  return(fit_params)
}


# Dirichlet Laplace ----
get_dirichlet_laplace_fit_params <- function(sim_cond, extra_params){
  api <-   extra_params$api
  fit_params <- list(api= api)
  return(fit_params)
}


# Dirichlet Laplace Omega ----
get_dirichlet_laplace_omega_fit_params <- function(sim_cond, extra_params){
  api <-   extra_params$api
  fit_params <- list(api= api)
  return(fit_params)
}


# Gaussians ----
get_gaussians_fit_params <- function(sim_cond, extra_params){
  
  extra_scale <- if (extra_params$extra_scale_flag) sqrt(sim_cond$n) else 1.0
  fit_params <- list(extra_scale=extra_scale)
  
  return(fit_params)
}

# Gaussians Omega ----
get_gaussians_omega_fit_params <- function(sim_cond, extra_params){
  
  g_type <-  extra_params$g_type
  
  g=1
  if(g_type == 'default'){
    # default is non informative
    # see the following papers: Robert 
    g <- sqrt(sim_cond$n*1.0)
  }else{
    g <- sqrt(extra_params$g)
    }
  
  fit_params <- list(g=g)
  
  return(fit_params)
}


# GIGG ----
get_gigg_fit_params <- function(sim_cond, extra_params){
  
  # a= 1/n, b= 0.5
  # a= 1/n, b= 1/n ... Might increase posterior computation too much
  # flag_ag should we use defaults for ag?
  # flag_bg should we use defaults for bg?
  
  fit_params <- NULL
  n <- sim_cond$n
  
  ag <- if (extra_params$flag_ag) 1/n else extra_params$ag
  bg <- if (extra_params$flag_bg) 1/n else extra_params$bg
  G <- sim_cond$Gs
  
  fit_params <- list( ag = ag,
                      bg= bg, 
                      G = G)
  
  return(fit_params)
}


# GIGG hierarchical----

get_gigg_hier_fit_params <- function(sim_cond, extra_params){
  
  # flag_bg should we use defaults for bg?
  bg <- if (extra_params$flag_bg) 0.5 else extra_params$bg
  G <- sim_cond$Gs
  
  fit_params <- list( bg= bg, 
                      G = G)
  
  return(fit_params)
  
  
}


# logit R2 ----

get_logitr2_fit_params <- function(sim_cond, extra_params){
  
  fit_params <- generate_r2_fit_params(extra_params)
  
  #  Inference configuration
  # Specifies how to perform inference under the logit R2 prior
  # Options: 
  # 1. Full bayes for mu, sigma
  # 2. Full bayes for mu, cor(sigma)  
  # 3. Full bayes for sigma only
  # 4. KL Divergence 
  # 5. KL Divergence scales only
  # 6. User specified
  
  fit_params$inference_config <- extra_params$inference_config
  
  return(fit_params)
}



get_logitr2_omega_fit_params <- function(sim_cond, extra_params){
  
  fit_params <- generate_r2_fit_params(extra_params)
  
  return(fit_params)
}

# Horseshoe ----
get_horseshoe_fit_params <- function(sim_cond, extra_params){
  
  fit_params <- list(NULL)
  
  return(fit_params)
}

# Horseshoe Omega ----
get_horseshoe_omega_fit_params <- function(sim_cond, extra_params){
  
  fit_params <- list(NULL)
  
  return(fit_params)
}


# Normal Gamma ----
get_normalgamma_fit_params <- function(sim_cond, extra_params){
  fit_params <- list(NULL)
  
  return(fit_params)
}

# Normal Gamma Omega ----
get_normalgamma_omega_fit_params <- function(sim_cond, extra_params){
  
  fit_params <- list(NULL)
  
  return(fit_params)
}


# R2D2 ----
get_r2d2_fit_params <- function(sim_cond, extra_params){
  
  fit_params <- generate_r2_fit_params(extra_params)
  
  return(fit_params)
}

# R2D2 Omega ----
get_r2d2_omega_fit_params <- function(sim_cond, extra_params){
  
  fit_params <- generate_r2_fit_params(extra_params)
  
  return(fit_params)
}

# R2D2 grouped ----
get_r2d2_grouped_fit_params <- function(sim_cond, extra_params){
  
  validate_params(extra_params, c("R2_mean", "R2_prec", "api_coefs", "api_groups"))
  
  fit_params <- list(
    R2_mean = extra_params$R2_mean,
    R2_prec = extra_params$R2_prec,
    gen_R2_alpha_function = extra_params$gen_R2_alpha_function,
    api_coefs = extra_params$api_coefs,
    api_groups = extra_params$api_groups, 
    G = sim_cond$Gs
  )
  
  return(fit_params)
}



# Regularised Horseshoe ----
get_rhorseshoe_fit_params <- function(sim_cond, extra_params){
  # Using brms default parameters
  # still requires p0

  fit_params <- list( hs_df = 1,
                       hs_df_global = 1, 
                       hs_df_slab = 4, 
                       hs_scale_slab = 2)
  
  return(fit_params)
}

# Regularised Horseshoe Omega ----
get_rhorseshoe_omega_fit_params <- function(sim_cond, extra_params){
  
  # Using brms default parameters
  # still requires p0?
  
  fit_params <- list( hs_df = 1,
                       hs_df_global = 1, 
                       hs_df_slab = 4, 
                       hs_scale_slab = 2)
  
  return(fit_params)
}








