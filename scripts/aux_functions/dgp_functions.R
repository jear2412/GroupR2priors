
#---- Data generating procedure
# In principle all dgps should return a list that contains
# the same fields. 

make_dgp <- function(params){
  sim_cond <- params$sim_cond #extract simulation condition
  name <- sim_cond$dgp #extract which dgp to use
  get(paste0(name, "_dgp"))(params)
  
}

#----- Generate Design Matrix X

gen_design <- function(params){
  #Generate a design matrix from a MVN with a special type of cov structure
  #Type of covariance matrix
  
  mu= params$mu # possible mean of mvnorm
  n= params$n
  seed= params$seed
  set.seed(seed)
  covx <- gen_covmatrix(params)
  X <- rmvnorm(n, mean= mu, sigma=covx)
  
  return(list(X=X, covx= covx))
}

#----- General dgp

general_dgp <- function(params){
  # The classical setting y= x'b+eps
  # eps ~ N(0, sigma)

  # The dgp receives a simulation condition
  sim_cond <- params$sim_cond
  #sim_params <- params$sim_params
  
  seed <- sim_cond$seed
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  #------ Generate data
  #--- Extract settings for data generation
  
  n <- sim_cond$n
  ntest <- sim_cond$ntest
  p <- sim_cond$p
  nu <- sim_cond$nu 
  type <- sim_cond$type
  rho <- sim_cond$rho
  R2 <- sim_cond$R2
  gencoef_function <- as.character(sim_cond$gencoef_function[1])
  
  #--- Generate data y and  b
  # same data for all fits!
  # list of parameters that will be used in data generating procedure
  
  # b coefficients
  b_Intercept <- rnorm(1,0,5)[1] 
  gen_coef <- get(gencoef_function, mode = "function")
  b <- gen_coef(sim_cond)
  
  # Covariance matrix of X
  covx <- gen_covmatrix(list(p=p,
                             type= type,
                             rho= rho,
                             block_size = sim_cond$block_size))
  
  #---- Generate sigma according to prespecified R2
  #sigma <- as.numeric(sqrt((1-R2)/R2 * t(b)%*%t(X)%*%X%*%b / n))
  sigma <- as.numeric( sqrt( (1-R2)/R2 * t(b)%*%covx%*%b )) 

  
  #  Data

  # Generate data
  #train
  X <- mvtnorm::rmvnorm(n+ntest, mean= rep(0,p), sigma= covx)
  mu_train <- cbind(rep(1,n), X)%*%c(b_Intercept,b)
  y <- rnorm(n, mu_train , sigma)
  
  #test 
  #needs a different seed
  if (!is.null(seed)) {
    set.seed(seed+2412+sum(rbinom(100,1,0.5)))
  }else{
    set.seed(2412)
  }
  
  Xtest <- mvtnorm::rmvnorm(ntest, mean= rep(0,p), sigma= covx)
  mu_test <- cbind(rep(1,ntest), Xtest)%*%c(b_Intercept,b)
  ytest <- rnorm(ntest, mu_test , sigma)
  
  #log_lik
  log_lik <- dnorm( y, mean= mu_train   , sd= sigma , log= TRUE)
  log_lik_test <-  dnorm( ytest, mean= mutest   , sd= sigma , log= TRUE)
  

  # Calculate Omega 
  # Specify how to calculate Omega
  # Options: identity, true, empirical, ledoit_linear, ledoit_nonlinear, bickel_banding, donoho_frobenius 
  Omega <- calculate_omega( list(omega_flag= sim_cond$omega_flag, 
                                   X = X, 
                                   covx= covx, 
                                   p = p)) 
  
  #vector of real parameters 
  real_theta <- list(b_Intercept = b_Intercept,
                 beta= b, 
                 sigma= sigma
                 )
  
  dgp_list <- list( seed=seed,
                    n = n, 
                    ntest = ntest,
                    p = p, 
                    nu = nu, 
                    type= type,
                    b_Intercept= b_Intercept, 
                    rho = rho,
                    R2 = R2,
                    real_theta= real_theta, 
                    y= y, 
                    ytest = ytest, 
                    X=X, 
                    Xtest= Xtest, 
                    mu_tilde= mu_train ,
                    mu_tilde_test= mu_test ,
                    log_lik = log_lik, 
                    log_lik_test = log_lik_test, 
                    sigma= sigma, 
                    corx= cov2cor(covx),
                    covx = covx,
                    Omega = Omega)
  
  return(dgp_list)
}

normal_means_dgp <- function(params){
  # Normal means case
  # y_i = b_i + eps
  # eps ~ N(0, sigma)
  
  # The dgp receives a simulation condition
  sim_cond <- params$sim_cond
  
  seed <- sim_cond$seed
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  #------ Generate data
  #--- Extract settings for data generation
  
  n <- sim_cond$n
  ntest <- sim_cond$ntest
  p <- sim_cond$p
  
  nu <- sim_cond$nu
  rho <- sim_cond$rho
  
  R2 <- sim_cond$R2
  gencoef_function <- as.character(sim_cond$gencoef_function[1])
  
  #--- Generate data y and  b
  # same data for all fits!

  # b coefficients
  b_Intercept <- 0
  gen_coef <- get(gencoef_function, mode = "function")
  b <- gen_coef(sim_cond)
  
  # Covariance matrix of X
  covx <- diag(1, p)
  
  #---- Generate sigma according to prespecified R2

  #  Data

  #sigma <- as.numeric(sqrt((1-R2)/R2 * t(b)%*%covx%*%b))

  
  # Train
  X <- diag(1, p)
  mu_train <-  b_Intercept + X%*%b
  sigma <- as.numeric(sqrt((1-R2)/R2 * t(b)%*%t(X)%*%X%*%b / n))
  y <- rnorm(n, mu , sigma)
  
  # Test 
  Xtest <- diag(1, p)
  mutest <-  b_Intercept + Xtest%*%b
  ytest <- rnorm(n, mutest , sigma)
  
  #log_lik
  log_lik <- dnorm( y, mean= mu_train   , sd= sigma , log= TRUE)
  log_lik_test <-  dnorm( ytest, mean= mutest   , sd= sigma , log= TRUE)
  
  # Calculate Omega 
  Omega <- diag(1, p)
  
  #vector of real parameters 
  real_theta <- list(b_Intercept = b_Intercept,
                     beta= b, 
                     sigma= sigma
  )
  
  dgp_list <- list( seed = seed,
                    n = n, 
                    ntest = ntest,
                    p = p, 
                    nu = nu, 
                    type= type,
                    b_Intercept= b_Intercept, 
                    rho = rho,
                    R2 = R2,
                    real_theta= real_theta, 
                    y= y, 
                    ytest = ytest, 
                    X=X, 
                    Xtest= Xtest, 
                    mu_tilde= mu_train ,
                    mu_tilde_test= mu_test,
                    log_lik = log_lik, 
                    log_lik_test = log_lik_test, 
                    sigma= sigma, 
                    corx= cov2cor(covx),
                    covx = covx,
                    Omega = Omega)
  
  return(dgp_list)
}



fusion_dgp <- function(params){
  # The classical setting y= x'b+eps
  # eps ~ N(0, sigma)
  
  # The dgp receives a simulation condition
  sim_cond <- params$sim_cond
  #sim_params <- params$sim_params
  
  seed <- sim_cond$seed
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  #------ Generate data
  #--- Extract settings for data generation
  
  n <- sim_cond$n
  ntest <- sim_cond$ntest
  p <- sim_cond$p
  nu <- sim_cond$nu 
  type <- sim_cond$type
  rho <- sim_cond$rho
  R2 <- sim_cond$R2
  gencoef_function <- as.character(sim_cond$gencoef_function[1])
  
  #--- Generate data y and  b
  # same data for all fits!
  # list of parameters that will be used in data generating procedure
  
  # b coefficients
  b_Intercept <- rnorm(1,0,5) 
  gen_coef <- get(gencoef_function, mode = "function")
  b <- gen_coef(sim_cond) #
  
  
  #---- Generate sigma according to prespecified R2
  #sigma <- as.numeric(sqrt((1-R2)/R2 * t(b)%*%t(X)%*%X%*%b / n))
  sigma <- as.numeric(sqrt((1-R2)/R2 * t(b)%*%covx%*%b))
  
  # Generate data
  #train
  X <- mvtnorm::rmvnorm(n+ntest, mean= rep(0,p), sigma= covx)
  mu_train <- cbind(rep(1,n), X)%*%c(b_Intercept,b)
  y <- rnorm(n, mu_train , sigma)
  
  #test 
  #needs a different seed
  if (!is.null(seed)) {
    set.seed(seed+2412+sum(rbinom(100,1,0.5)))
  }else{
    set.seed(2412)
  }
  
  Xtest <- mvtnorm::rmvnorm(ntest, mean= rep(0,p), sigma= covx)
  mu_test <- cbind(rep(1,ntest), Xtest)%*%c(b_Intercept,b)
  ytest <- rnorm(n, mu_test , sigma)
  
  #log_lik
  log_lik <- dnorm( y, mean= mu_train   , sd= sigma , log= TRUE)
  log_lik_test <-  dnorm( ytest, mean= mutest   , sd= sigma , log= TRUE)
  
  
  # Calculate Omega 
  # Specify how to calculate Omega
  # Options: identity, true, empirical, ledoit_linear, ledoit_nonlinear, bickel_banding, donoho_frobenius 
  Omega <- calculate_omega( list(omega_flag= sim_cond$omega_flag, 
                                 X = X, 
                                 covx= covx, 
                                 p = p)) 
  
  #vector of real parameters 
  real_theta <- list(b_Intercept = b_Intercept,
                     beta= b, 
                     sigma= sigma
  )
  
  dgp_list <- list( seed=seed,
                    n = n, 
                    ntest = ntest,
                    p = p, 
                    nu = nu, 
                    type= type,
                    b_Intercept= b_Intercept, 
                    rho = rho,
                    R2 = R2,
                    real_theta= real_theta, 
                    y= y, 
                    ytest = ytest, 
                    X=X, 
                    Xtest= Xtest, 
                    mu_tilde= mu[I,] ,
                    mu_tilde_test= mu[-I,] ,
                    log_lik = log_lik, 
                    log_lik_test = log_lik_test, 
                    sigma= sigma, 
                    corx= cov2cor(covx),
                    covx = covx,
                    Omega = Omega)
  
  return(dgp_list)
}


#----- General sbc data gen

general_sbc_dgp <- function(params){
  # The classical setting y= x'b+eps
  # eps ~ N(0, sigma)
  
  # The dgp receives a simulation condition
  sim_cond <- params$sim_cond
  real_theta <-  params$real_theta
  
  seed <- sim_cond$seed
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  #------ Generate data
  #--- Extract settings for data generation
  
  n <- sim_cond$n
  ntest <- sim_cond$ntest
  p <- sim_cond$p
  type <- sim_cond$type
  b_Intercept <- rnorm(1,0,5)[1] #See stan file! TODO: change to a distribution
  rho <- sim_cond$rho
  
  #--- Generate data y and  b
  # same data for all fits!
  # list of parameters that will be used in data generating procedure
  
  b <- real_theta$beta
  sigma <- real_theta$sigma
  
  # Covariance matrix of X
  covx <- gen_covmatrix(list(p=p,
                             type= type,
                             rho= rho))
  
  Omega <-  cov2cor(solve(covx))
  
  #  Data
  TX <- mvtnorm::rmvnorm(n+ntest, mean= rep(0,p), sigma= covx)
  mu <- cbind(rep(1,n+ntest), TX)%*%c(b_Intercept,b)
  Ty <- as.numeric(rnorm(n+ntest,mu, sigma)) 
  
  I <- sample( c(1:(n+ntest)), n )
  
  # Train
  X <- TX[I,]
  y <- Ty[I]
  
  # Test 
  Xtest <- TX[-I,]
  ytest <- Ty[-I]

  # log_lik 
  log_lik <- dnorm( y, mean= mu[I,] , sd= sigma , log= TRUE)
  # perhaps the problem is in the mean mu
  # what is mu considering? 
  # the mu test here is not the same as the one in stan perhaps?
  
  log_lik_test <-  dnorm( ytest, mean= mu[-I,], sd= sigma , log= TRUE)
  
  
  dgp_list <- list( seed= seed,
                    n = n, 
                    ntest = ntest,
                    p = p, 
                    type= type,
                    rho = rho,
                    y= y, 
                    ytest = ytest, 
                    X=X, 
                    Xtest= Xtest, 
                    mu_tilde= mu[I,] ,
                    mu_tilde_test= mu[-I,] ,
                    log_lik = log_lik, 
                    log_lik_test = log_lik_test, 
                    sigma= sigma, 
                    covx = covx,
                    Omega = Omega,
                    real_theta = c( b_Intercept = b_Intercept, 
                                    real_theta))
  
  return(dgp_list)
}

#----- Boss et al dgp

boss0_dgp <- function(params){
  # Data generating procedure specified in boss et al
  # See simulation 0 in our paper for rcon, rdist
  # See simulation 1 for rcoef
  
  sim_cond <- params$sim_cond
  
  seed <- sim_cond$seed
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  n <- sim_cond$n
  ntest <- sim_cond$ntest
  p <- sim_cond$p
  G <-  sim_cond$Gs # number of groups
  rho_in <- sim_cond$rho_in  # within group correlation
  rho_out <- sim_cond$rho_out # between group correlation
  R2 <-  sim_cond$R2
  type <- sim_cond$type
  
  # Number of covariates inside each group
  group_ps <-  rep(sim_cond$p/G, G)  
  
  # Covariance matrix of X
  block <- diag(p/G)+rho_in -diag(p/G)*rho_in
  covx <- kronecker(diag(G),block)
  covx[covx==0] <- rho_out
  
  # Generate beta BOSS dgp
  b_Intercept <- rnorm(1,0,5)[1] #See stan file! TODO: change to a distribution
  b <- generate_beta_boss(type, p, G)
  
  # Generate sigma
  sigma <- as.numeric( sqrt( (1-R2)/R2 * t(b)%*%covx%*%b )) 
  #sigma <- as.numeric(sqrt((1-R2)/R2 * t(b)%*%t(X)%*%X%*%b / n))
  sigma
  
  # Generate data
  # train
  X <- mvtnorm::rmvnorm(n, mean= rep(0,p), sigma= covx)
  mu_train <- cbind(rep(1,n), X)%*%c(b_Intercept,b)
  y <- rnorm(n, mu_train , sigma)

  # test 
  # needs a different seed
  
  if (!is.null(seed)) {
    set.seed(seed+2412+sum(rbinom(100,1,0.5)))
  }else{
    set.seed(2412)
  }
  
  Xtest <- mvtnorm::rmvnorm(ntest, mean= rep(0,p), sigma= covx)
  mu_test <- cbind(rep(1,ntest), Xtest)%*%c(b_Intercept,b)
  ytest <- rnorm(ntest, mu_test , sigma)
  
  # Standardize here
  # receive coefficients and destandarize
  
  # y ---  
  
  # Only for inference 
  # scale of b? in the generated quantities destandardize coefficients and use those for pred
  
  # sigma_xi * b_i
  # Best practice: Scale the train and test individually 
  
  # do it only for inference and bring it back for prediction (based on mean 
  # and sd of train!)
  
  # Log likelihood
  
  log_lik <- dnorm( y, mean= mu_train   , sd= sigma , log= TRUE)
  log_lik_test <-  dnorm( ytest, mean= mu_test  , sd= sigma , log= TRUE)
  
  # vector of real parameters 
  
  real_theta <- list(b_Intercept = b_Intercept,
                 beta= b, 
                 sigma= sigma)
  
  dgp_list <- list( seed=seed,
                  n = n, 
                  ntest = ntest,
                  p = p, 
                  b_Intercept = b_Intercept, 
                  R2 = R2,
                  real_theta= real_theta, 
                  type= type,
                  y= y, 
                  ytest = ytest, 
                  X = X, 
                  Xtest = Xtest, 
                  rho_in = rho_in, 
                  rho_out = rho_out, 
                  groups_n = G, 
                  group_ps = group_ps,
                  mu_tilde = mu_train ,
                  mu_tilde_test = mu_test ,
                  log_lik = log_lik, 
                  log_lik_test = log_lik_test, 
                  sigma = sigma, 
                  corx= cov2cor(covx),
                  covx = covx)
  
  return(dgp_list)
  
}

# MCMC --- plots, tables, 
# Table -- ESS, Rhat (max, average but this isnt so informative since you have so many Z variables)
# Divergences? It would make sense in our case. Only if we see a huge problem from the models.
# Rhat box plot , ESS box plot

# horizontal: model names 
# Coefficients 
# Start by showing box plots for everything 

# R2D2 go





