#---- Function to Create R2D2 and R2D2 Grouped Lists ----


create_fit_params <- function(id, mcmc_name, fit, extra_params) {
  list(
    id = id,
    mcmc_name = mcmc_name,
    fit = fit,
    extra_params = extra_params
  )
}


create_r2d2_list <- function(id, mean_R2, prec_R2, api) {
  list(
    id = id,
    mcmc_name = "r2d2",
    fit = "r2d2",
    extra_params = list(
      R2_mean = mean_R2,
      R2_prec = prec_R2,
      gen_R2_alpha_function = "R2_alpha_api",
      api = api
    )
  )
}

create_r2d2_grouped_list <- function(id, mean_R2, prec_R2, api_coefs, api_groups) {
  list(
    id = id,
    mcmc_name = "r2d2_grouped",
    fit = "r2d2_grouped",
    extra_params = list(
      R2_mean = mean_R2,
      R2_prec = prec_R2,
      gen_R2_alpha_function = "R2_alpha_api",
      api_coefs = api_coefs,
      api_groups = api_groups
    )
  )
}

#----Beta Prime ----

betaprime_list <- create_fit_params( "BP", "betaprime", "betaprime", 
                                     list(a = 0.5, b = 1))

#----Beta Prime Hier----

betaprimehier_list <- create_fit_params( "BPhier", "betaprime_hier", "betaprime_hier",
                                         list(b = 0.5))

# 0.5, 0.5 Horseshoe

#---- R2D2 ----

r2d2_listdefault <- create_r2d2_list("D2default", 0.5, 1, 0.5)
r2d2_listnew <- create_r2d2_list("D2new", 1/3, 3, 0.5)
#r2d2_listnewshrink <- create_r2d2_list("D2newshrink", 1/3, 3, 0.05)
r2d2_listunif <- create_r2d2_list("D2unif", 0.5, 2, 1)

#---- Grouped R2D2 ----

r2d2_grouped_listdef1 <- create_r2d2_grouped_list("D2def1g", 0.5, 1, 0.5, 1)
r2d2_grouped_listdef2 <- create_r2d2_grouped_list("D2def2g", 0.5, 1, 1, 0.5)
#r2d2_grouped_listdef3 <- create_r2d2_grouped_list("D2def3g", 0.5, 1, 0.5, 0.5)

r2d2_grouped_listnew1 <- create_r2d2_grouped_list("D2new1g", 1/3, 3, 0.5, 1) 
r2d2_grouped_listnew2 <- create_r2d2_grouped_list("D2new2g", 1/3, 3, 1, 0.5)
#r2d2_grouped_listnew3 <- create_r2d2_grouped_list("D2new3g", 1/3, 3, 0.5, 0.5)

#r2d2_grouped_listnewshrink1 <- create_r2d2_grouped_list("D2newshrink1g", 1/3, 3, 1, 0.1)
#r2d2_grouped_listnewshrink2 <- create_r2d2_grouped_list("D2newshrink2g", 1/3, 3, 0.1, 1)
#r2d2_grouped_listnewshrink3 <- create_r2d2_grouped_list("D2newshrink3g", 1/3, 3, 0.1, 0.1)

r2d2_grouped_listunif <- create_r2d2_grouped_list("D2unifg", 0.5, 2, 1, 1) #Completely Uniform

#---- GIGG ----

# flag_ag : TRUE use default of 1/n for a_g
# flag_bg : TRUE use default of 1/n for b_g

# gigg standard 
# giggh hierarchical on a_g


gigg_list <- create_fit_params( "gigg", "gigg", "gigg", 
                                list( flag_ag = FALSE,
                                      flag_bg = FALSE, 
                                      ag = 0.5, bg = 0.5 ) )

gigg_listnh <- create_fit_params( "giggnh", "gigg", "gigg", 
                                  list( flag_ag = TRUE, 
                                        flag_bg = FALSE, 
                                        bg = 0.5 ) )

gigg_listnn <- create_fit_params( "giggnn", "gigg", "gigg", 
                                  list( flag_ag = TRUE,
                                        flag_bg = TRUE) )

#---- GIGG Hierarchical ----

gigghier_list <- create_fit_params("gigghier","gigg_hier","gigg_hier", 
                                   list( flag_ag = FALSE, flag_bg = FALSE, bg = 0.5))

#---- HS ----

horseshoe_list <- create_fit_params( "HS","horseshoe","horseshoe", list() )

#---- RHS ----

rhorseshoe_list <- create_fit_params( "RHS","rhorseshoe","rhorseshoe", list() )

#---- Output ----

# Many models
fit_params <- list(
  betaprime_list,
  betaprimehier_list,
  r2d2_listdefault,
  r2d2_listnew,
  #r2d2_listnewshrink,
  r2d2_listunif,
  r2d2_grouped_listdef1,
  r2d2_grouped_listdef2,
  #r2d2_grouped_listdef3,
  r2d2_grouped_listnew1,
  r2d2_grouped_listnew2,
  #r2d2_grouped_listnew3,
  #r2d2_grouped_listnewshrink1,
  #r2d2_grouped_listnewshrink2,
  #r2d2_grouped_listnewshrink3,
  r2d2_grouped_listunif,
  gigg_list,
  gigg_listnh,
  gigg_listnn,
  gigghier_list,
  horseshoe_list,
  rhorseshoe_list
)