# Fit parameter functions
# Update model parameters once data simulation condition is known
# Used within the simulation and gives the possibility
# to make fit_params data dependent.
# Example: a hyperparameter might depend on the sample size or number o covariates
# Example: you might want to use data dependent quantities 

#---- General Functions ----

#---- Make the MCMC params 

make_fit_params <- function(name,fit_params, data_gen_params){
  get(paste0(name, "_fit_params"))(fit_params, data_gen_params)
}

#---- MCMC params


#--- Beta Prime ----

betaprime_fit_params <- function(fit_params, data_gen_params){
  a <- fit_params$a
  b <- fit_params$b
  return( list(a = a, b= b) )
  
}

#--- Beta Prime Hierarchical ----

betaprime_hier_fit_params <- function(fit_params, data_gen_params){
  #a <- fit_params$a
  b <- fit_params$b
  return( list(b= b) )
  
}


#--- Dirichlet Laplace ----

dirichlet_laplace_fit_params <- function(fit_params, data_gen_params){
  
  p <- data_gen_params$p
  api <- fit_params$api
  alpha <- rep(api, p)
  return( list(alpha = alpha) )
  
}

#--- Dirichlet Laplace Omega ----
dirichlet_laplace_omega_fit_params <- function(fit_params, data_gen_params){
  
  p <- data_gen_params$p
  api <- fit_params$api
  alpha <- rep(api, p)
  Omega <- data_gen_params$Omega
  return( list(alpha = alpha,
               Omega = Omega) )
  
}

#--- Gaussians ----
gaussians_fit_params <-  function(fit_params, data_gen_params){
  #fit-specific params
  
  return(list(extra_scale= fit_params$extra_scale ))
  
}

#--- Gaussians Omega ----
gaussians_omega_fit_params <-  function(fit_params, data_gen_params){
  #fit-specific params
  
  Omega <- data_gen_params$Omega
  g <- fit_params$g
  
  return(list( g=g,
               Omega= Omega, 
               dummy= NULL ))
  
}
 
#--- GIGG ----
gigg_fit_params <- function(fit_params= NULL, data_gen_params){
  #fit-specific params
  groups_n <- data_gen_params$groups_n
  p <- data_gen_params$p
  
  # JMLR 2011 -- more efficient
  # Use defaults at the moment
  
  #TODO: IMPORTANT! GIGG runs only on same group sizes 13.05.2024
  ag <- rep(fit_params$ag, groups_n)
  bg <- rep(fit_params$bg, p)
  
  
  pg <- rep( c(1:(groups_n)), each= p/groups_n ) 
  
  return(list( ag= ag, 
               bg= bg, 
               pg= pg))
  
}


#--- GIGG hierarchical ----

gigg_hier_fit_params <- function(fit_params= NULL, data_gen_params){
  #fit-specific params
  groups_n <- data_gen_params$groups_n
  p <- data_gen_params$p
  bg <-  fit_params$bg
  
  #TODO: IMPORTANT! GIGG runs only on same group sizes 13.05.2024
  pg <- rep( c(1:(groups_n)), each= p/groups_n ) 
  
  bg  <-  rep( bg , groups_n)
  
  return(list( pg= pg , 
               bg = bg))
  
}

#--- logit R2 ----

logitr2_fit_params <- function(fit_params, data_gen_params){
  
  p <- data_gen_params$p
  
  # Fit-specific parameters
  R2_mean <- fit_params$R2_mean
  R2_prec <- fit_params$R2_prec
  
  # Alpha parameters
  alpha_params <- fit_params$gen_R2_alpha_params
  alpha_params$p <- p
  
  # Generate R2 alpha
  gen_R2_alpha <- get(fit_params$gen_R2_alpha_function,
                      mode = "function")
  
  R2_alpha <- gen_R2_alpha(alpha_params)
  
  # Specifies how to perform inference under the logit R2 prior
  # Options: 
  # 1. Full Bayes for mu, sigma (full_bayes_mu_sigma)
  # 2. Full Bayes for mu, cor(sigma) (full_bayes_mu_cor)
  # 3. Full Bayes for sigma only (full_bayes_sigma_only)
  # 4. KL Divergence (kl_divergence)
  # 5. KL Divergence scales only (kl_divergence_scales)
  # 6. User specified (user_specified)
  
  # Extract the mode
  inference_config <- fit_params$inference_config
  
  flag <- inference_config$method
  
  if (flag == "full_bayes_mu_sigma") {
    
    inference_list <- list(
      method = "full_bayes_mu_sigma",
      eta = inference_config$eta
    )
    
  } else if (flag == "full_bayes_mu_cor") {
    
    inference_list <- list(
      method = "full_bayes_mu_cor", 
      eta = inference_config$eta
    )
  } else if (flag == "full_bayes_sigma") {
    
    inference_list <- list(
      method = "full_bayes_sigma",
      eta = inference_config$eta ,
      mu_logitphi = rep(0, p)
    )
  } else if (flag == "kl_divergence") {
    
    # Calculate KL divergence 
    klparams <- kl.diri.logitnormal(R2_alpha)
    mu_logitphi <- klparams$mu
    chol_sigma_logitphi <- as.matrix(t(chol(klparams$Sigma)))
    
    inference_list <- list(
      method = "kl_divergence",
      mu_logitphi = mu_logitphi, 
      chol_sigma_logitphi = chol_sigma_logitphi
    )
    
  } else if (flag == "kl_divergence_scales") {
    
    # Calculate KL divergence 
    klparams <- kl.diri.logitnormal(R2_alpha)
    mu_logitphi <- klparams$mu
    chol_sigma_logitphi <- as.matrix(t(chol( diag(diag(klparams$Sigma)) ) ) )
    
    inference_list <- list(
      method = "kl_divergence",
      mu_logitphi = mu_logitphi, 
      chol_sigma_logitphi = chol_sigma_logitphi
    )
    
  } else if (flag == "user_specified") {
    
    # How to specify mu? 
    # TODO: Perhaps add a function here on how to specify mu?
    
    mu_logitphi = inference_config$mu_logitphi
    sigma_logitphi = as.matrix(t(chol(diag(rep(inference_config$sigma_logitphi^2, p)) )))
    
    inference_list <- list(
      method = "user_specified",
      mu_logitphi = mu_logitphi, 
      sigma_logitphi = sigma_logitphi
    )
  } else {
    stop("Invalid inference mode specified in `inference_config$mode`")
  }
  
  return(c(
    list( R2_mean = R2_mean,  
          R2_prec = R2_prec,
          R2_alpha = R2_alpha
    ),
    inference_list
  ))
  
}



logitr2_omega_fit_params <- function(fit_params, data_gen_params){
  
  Omega <- data_gen_params$Omega
  
  return(c(logitr2_fit_params(fit_params, data_gen_params), 
        list(Omega = Omega)))
  
  
}



#---- Horseshoe ----
horseshoe_fit_params <- function(fit_params, data_gen_params){
  #fit-specific params
  
  return(list( dummy= NULL ))
  
}

#---- Horseshoe Omega ----
horseshoe_omega_fit_params <- function(fit_params, data_gen_params){
  #fit-specific params

  Omega <- data_gen_params$Omega
  
  return(list( Omega= Omega, dummy= NULL ))
  
}

#---- Normal Gamma ----

normalgamma_fit_params <- function(fit_params, data_gen_params){
  #fit-specific params
  return(list( dummy= NULL ))
}

#---- Normal Gamma Omega ----

normalgamma_omega_fit_params <- function(fit_params, data_gen_params){
  #fit-specific params
  Omega <- data_gen_params$Omega
  
  return(list( Omega= Omega, dummy= NULL ))
  
}

#--- R2D2 ----

r2d2_fit_params <- function(fit_params, data_gen_params){
  #fit-specific params
  R2_mean=  fit_params$R2_mean # R2 mean 
  R2_prec=  fit_params$R2_prec # R2 prec
   
  alpha_params= fit_params$gen_R2_alpha_params # alpha vector
  alpha_params$p= data_gen_params$p 
  
  # How to generate the alpha vector?
  gen_R2_alpha <- get( fit_params$gen_R2_alpha_function, 
                         mode = "function")
  
  R2_alpha = gen_R2_alpha(alpha_params)
  
  return(list( R2_mean= R2_mean,  R2_prec= R2_prec , R2_alpha= R2_alpha  ))
  
}

r2d2_omega_fit_params <- function(fit_params, data_gen_params){

  Omega <- data_gen_params$Omega
  
  return(c( r2d2_fit_params(fit_params, data_gen_params), 
     list(Omega = Omega)))
  
}

#--- R2D2 Grouped ----

r2d2_grouped_fit_params <- function(fit_params, data_gen_params){
  #Fit-specific params
  R2_mean=  fit_params$R2_mean
  R2_prec=  fit_params$R2_prec
  
  alpha_params= fit_params$gen_R2_alpha_params
  alpha_params$G= data_gen_params$groups_n
  
  gen_R2_alpha <- get( fit_params$gen_R2_alpha_function, 
                         mode = "function")
  
  # First decomposition. 
  # group alpha
  
  alpha_params$p = data_gen_params$groups_n
  alpha_params$api= fit_params$api_groups
  R2_alpha_groups = gen_R2_alpha(alpha_params)
  
  
  # Second decomposition
  # alpha inside groups
  alpha_params$p= data_gen_params$p
  alpha_params$api= fit_params$api_coefs
  R2_per_group_alphas = gen_R2_alpha(alpha_params)
  
  return(list( R2_mean= R2_mean, 
               R2_prec= R2_prec , 
               #R2_alpha= R2_alpha ,
               R2_alpha_groups = R2_alpha_groups,
               R2_per_group_alphas = R2_per_group_alphas))
  
}



#--- Regularized Horseshoe ----
rhorseshoe_fit_params <- function(fit_params, data_gen_params){
  #fit-specific params
  
  hs_df =  fit_params$hs_df
  hs_df_global = fit_params$hs_df_global
  hs_df_slab = fit_params$hs_df_slab
  hs_scale_slab = fit_params$hs_scale_slab
  p0 = data_gen_params$p*0.5 
  
  
  return(list(hs_df = hs_df, 
              hs_df_global= hs_df_global, 
              hs_df_slab= hs_df_slab, 
              hs_scale_slab= hs_scale_slab, 
              p0= p0))
  
}

rhorseshoe_omega_fit_params <- function(fit_params, data_gen_params){
  #fit-specific params
  
  hs_df =  fit_params$hs_df
  hs_df_global = fit_params$hs_df_global
  hs_df_slab = fit_params$hs_df_slab
  hs_scale_slab = fit_params$hs_scale_slab
  p0 = data_gen_params$p*0.5
  
  Omega <- data_gen_params$Omega
  
  return(list(hs_df = hs_df, 
              hs_df_global= hs_df_global, 
              hs_df_slab= hs_df_slab, 
              hs_scale_slab= hs_scale_slab, 
              p0= p0, 
              Omega = Omega))
  
}






