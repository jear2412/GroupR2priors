
#--- Generate coefficients

gen_coef_fixed3 <- function(params){
  # generate a p dimensional vector of coefficients with fixed entries
  # params is a list that contains:
  # p: dimension of the vector
  p= params$p
  b= c(rep(3,5), rep(0,p-10) , rep(3,5)) 
  return(b)
}


gen_coef_fixed7 <- function(params){
  # generate a p dimensional vector of coefficients with fixed entries
  # params is a list that contains:
  # p: dimension of the vector
  p= params$p
  b= c(rep(7,5), rep(0,p-10) , rep(7,5)) 
  return(b)
}



gen_coef_normal_means <- function(params){
  # generate a p dimensional vector of coefficients with fixed entries
  # params is a list that contains:
  # p: dimension of the vector
  p= params$p
  b= c(rep(7,5), rep(0,p-5)) 
  return(b)
}



gen_coef_random <- function(params){
  # generate a p dimensional vector of coefficients with random entries
  # params is a list that contains:
  # p: dimension of the vector
  p= params$p
  b= c(rnorm(5, 0, 3), rep(0,p-10) , rnorm(5, 0, 3)) 
  return(b)
}

gen_coef_random_sparse_blocks <- function(params){
  # generate a p dimensional vector of coefficients with sparse blocks
  # params is a list that contains:
  # p: dimension of the vector
  block_size = 5 # blocks of size 10
  p= params$p
  num_blocks = p/block_size # how many blocks?
  nu= params$nu #sparsity per block
  b= c(replicate(num_blocks, rnorm(block_size, 0, 3)*rbinom(block_size , 1 , 1-nu) ))
  return(b)
}


gen_coef_fixed_and_random_blocks <- function(params){
  
  # params is a list that contains:
  # p: dimension of the vector
  # nu: sparsity 
  p = params$p 
  nu= params$nu
  b = c( rep(5,5), rnorm(p-10, 0, 3)*rbinom(p-10, 1 , 1-nu),rep(5,5))
  return(b)
}



gen_coef_sparse_norm <- function(params){
  # params is a list that contains:
  # p: dimension of the vector
  # seed: self explanatory
  # 1-nu expected propotion of sparsity
  
  seed= params$seed
  p= params$p
  nu= params$nu #1-nu is the expected proportion of sparsity
  
  set.seed(seed)
  b= rnorm(p, 0, 3)*rbinom(p, 1 , 1-nu)
  
  return(b)
}


gen_coef_sparse_norm_cor <- function(params){
  # params is a list that contains:
  # p: dimension of the vector
  # seed: self explanatory
  # 1-nu expected propotion of sparsity
  
  seed= params$seed
  p= params$p
  nu= params$nu #1-nu is the expected proportion of sparsity
  
  set.seed(seed)
  omega = gen_covmatrix( list( p = p, 
                               type = "ar", 
                               rho = 0.8))
  
  sigmab = 3
  covb <- diag( rep( sigmab, p) ) %*% omega %*%  diag( rep(sigmab, p) )
  dense_b <-  mvtnorm::rmvnorm(1, mean = rep(0, p) , sigma = covb )[1,]
  sparse_mask <- rbinom(p, 1 , 1-nu)  
  b <- dense_b * sparse_mask
  
  
  return(b)
}





gen_coef_null <- function(params){
  p= params$p
  return(rep(0, p))
}

gen_coef_fixed_signal <- function(params){
  p= params$p
  return(rep(3,p)) 
}

gen_coef_groups <- function(params){

  # params is a list that contains:
  # ngroups: number of groups
  # ps: how many covariates inside each group. length(ps) is equal to ngroups
  # nus: vector of expected sparsity per group
  # seed: self explanatory
  # group_gen_coef_functions:  coefficient functions used inside each group
  # TODO: should we also specify the sd of b here?
  
  ngroups= params$groups_n #number of groups
  ps = params$group_ps 
  nus= params$group_nus
  
  seed= params$seed #careful here!
  set.seed(seed)
  seeds= sample(1000000000:.Machine$integer.max,
                size = ngroups)
  
  b=c()
  for(i in 1:ngroups){
    p= ps[i] 
    nu= nus[i]
    params_temp= list(p=p, nu=nu, seed= seeds[i])
    #get coefficient function
    gen_coef_fn <- get( params$group_gen_coef_functions[i], 
                        mode = "function")
    b=c(b,gen_coef_fn(params_temp))
  }
  b
}

gen_coef_r2d2 <- function(params){
  seed= params$seed
  p= params$p
  r2mean= params$r2mean
  r2prec= params$r2prec
  sigma= params$sigma
  set.seed(seed)
  R2 =rbeta(1, r2mean*r2prec, (1-r2mean)*r2prec) #r2
  T2= R2/(1-R2) #tau2
  
  alpha_params= params$gen_R2D2_alpha_params
  alpha_params$p= params$p
  
  gen_R2D2_alpha <- get( params$gen_R2D2_alpha_function, mode = "function")
  R2D2_alpha = gen_R2D2_alpha(alpha_params)
  
  Phi=gtools::rdirichlet(1,R2D2_alpha)[1,]  
  lambdas= sqrt(T2*Phi) #lambdas are scales
  bcov=  diag( (sigma*lambdas)^2 )
  beta= mvtnorm::rmvnorm( 1, mean= rep(0, p), sigma = bcov)[1,] #real population level effects
  
  #Should we truncate the prior? Note that censoring is not the same as truncation
  flag= params$flag
  if(flag){
    bound = params$bound
    
    beta= tmvnsim::tmvnsim(1, p, 
                           lower= rep(-bound, p), 
                           upper= rep(bound, p), 
                           means= rep(0,p), 
                           sigma= bcov)$samp
    
    #beta[ beta> bound]= bound
    #beta[ beta< -bound]= -bound
    
    return(beta)
  }
  else{
    return(beta)
  }
  
}


generate_beta_boss <- function(type, p, G, additional_params = list()) {
  b <- array(0, c(p, 1))
  
  if(type=="con"){
    # Concentrated. First element of each group has a signal
    b[seq(1,p,p/G)] <- 5.125
  } else if(type == "dist"){
    # Distributed: Only first group has signal and it is distributed across the elements
    b[1:(p/G)] <- t(rep(0.5, p/G ))
    
  } else if(type=="rcon"){
    # Random concentrated. First element of each group has a random signal
    b[seq(1,p,p/G)] <- rnorm( G,0, 3)
  } else if (type == "rdist"){
    # Random distributed: Only first group has random signal and it is distributed across the elements
    b[1:(p/G)] <-t(rnorm( p/G, 0, 3))
  }  else if( type == "nrdist"){
    # Usual sparsity 
    b <- rnorm(p, 0, 3)
    nu <- 0.80 
    b <- b*rbinom(p, 1, 1-nu)
    
  } else if( startsWith(type, "rcoef") ){
    #Random Coefficients
    b <- gen_coef_random_boss(p, G, type)
  } 
  return(b)
  
}

gen_coef_random_boss <- function(p, G, type ="rcoef0.5") {
  # Random Coefficients Initialization
  b <- array(0, c(p, 1))  # p coefficients initialized to zero
  
  # Extract and convert to numeric
  extracted_value <- as.numeric(sub("rcoef", "", type))  
  
  # Set a default value if extraction fails (i.e., if 'extracted_value' is NA)
  eta <- ifelse(is.na(extracted_value), 0.5, extracted_value)  # Defaults to 0.5
  
  # Randomly determine Group 1 behavior
  flag <- rbinom(1, 1, 0.5)  # Binary flag (0 or 1)
  
  # Group 1 coefficient assignment
  group_size <- p / G  # Size of each group
  
  if (flag == 1) {
    b[1] <- 5.125  # Assign high value to the first coefficient
  } else {
    b[1:group_size] <- eta  # Assign small values to the first group
  }
  
  # Define index ranges for remaining groups
  lower_bounds <- seq(1 + group_size, p, group_size)
  upper_bounds <- seq(2 * group_size, p, group_size)
  
  # Loop through the remaining groups (Group 2 to G)
  for (i in 1:(G - 1)) {
    # Random flag to determine group behavior (concentrated, distributed, zero)
    group_flag <- which(rmultinom(1, 1, c(0.2, 0.2, 0.6)) == 1)
    
    # Initialize temporary array for current group
    group_coeffs <- numeric(group_size)
    
    if (group_flag == 1) {
      # Concentrated group: first element of the group gets a large value
      group_coeffs[1] <- 5.125
    } else if (group_flag == 2) {
      # Distributed group: all elements in the group get a small value
      group_coeffs <- rep(eta, group_size)
    } else if (group_flag == 3) {
      # Zero group: all elements remain zero
      group_coeffs <- rep(0, group_size)
    }
    
    # Assign the computed coefficients to the appropriate indices in b
    b[lower_bounds[i]:upper_bounds[i]] <- group_coeffs
  }
  
  return(b)
}

# TODO:add
# rsparse1 -  1 nonzero 
# same structure nonrandom designs -- con dist
# for the random lets just use the same







