###########################
### MODEL CODE FOR GRO3 ###
###########################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load data
source("03A_GRO3_DataPrep.R")

# define different prior specifications for b_ibd and b_ped
prior_specs <- list(
  default = list(prior_b_mu =  0, prior_b_sd = 0.5),
  wide    = list(prior_b_mu =  0, prior_b_sd = 5),
  pos     = list(prior_b_mu =  1, prior_b_sd = 1),
  neg     = list(prior_b_mu = -1, prior_b_sd = 1)
)

# save model code in function
fit_gro3 <- function(dat, priors, chains = 4, cores = 4, iter = 2000, ...) {
  ulam(
    alist(
      y ~ poisson(lambda), # likelihood function for count data
      log(lambda) <- a[dyad_sex] # intercept per sex combination
      + logh # offset: observation effort
      + b_ibd[dyad_sex]*ibd_sqrt # slope of r_IBD, stratified by sex
      + b_ped[dyad_sex]*ped_sqrt # slope of r_PED, stratified by sex
      + b_kinline[kinline] # intercept of kinline
      + b_sex1[sex_id1] + b_sex2[sex_id2] # intercepts for groomer sex and groomee sex
      + r_year[year_id] # random effect of year
      + gr[groomer_id,1] # random effect or groomer ID
      + gr[groomee_id,2] # random effect or groomee ID
      + gr[groomer_id,3]*ibd_sqrt # random slope r_IBD within groomer
      + gr[groomer_id,4]*ped_sqrt # random slope r_PED within groomer
      + d[dyad_id,groomer_in_dyad], # random effect of dyad ID

      # prior for intercept
      vector[n_dyadsex]: a ~ normal(-5,1), # prior for intercept
      vector[n_dyadsex]: b_ibd ~ normal(prior_b_mu, prior_b_sd), # prior for b_ibd
      vector[n_dyadsex]: b_ped ~ normal(prior_b_mu, prior_b_sd), # prior for b_ped
      vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
      vector[n_sex]: b_sex1 ~ normal(0, 0.5), # prior for groomer sex
      vector[n_sex]: b_sex2 ~ normal(0, 0.5), # prior for groomee sex
      vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
      sigma_r ~ half_normal(0,0.5), # prior for sigma_r
      
      matrix[N_id,4]:gr <- 
        compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
      matrix[4,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
      cholesky_factor_corr[4]:L_Rho_gr ~ lkj_corr_cholesky(10), # set a regularising prior on the Cholesky factor of the correlation matrix
      vector[4]:sigma_gr ~ half_normal(0,0.5), # set a weakly informative prior on the standard deviations (variances) of the 4 traits
      gq> matrix[4,4]:Rho_gr <<- Chol_to_Corr(L_Rho_gr), # reconstruct the readable correlation matrix from its Cholesky factor
      
      matrix[N_dyads,2]:d <-
        compose_noncentered(rep_vector(sigma_d,2), L_Rho_d, z), # combine scale, correlation, and standardised deviations to calculate actual dyadic effects
      matrix[2,N_dyads]:z ~ normal(0, 1), # assign a standard normal distribution to the standardised dyad matrix
      cholesky_factor_corr[2]:L_Rho_d ~ lkj_corr_cholesky(4), # set a regularising prior on the Cholesky factor of the dyadic correlation matrix
      sigma_d ~ exponential(1), # set an exponential prior on the dyadic standard deviation
      gq> matrix[2,2]:Rho_d <<- Chol_to_Corr(L_Rho_d) # reconstruct the readable 2x2 dyadic correlation matrix
      
    ), 
    data=c(dat,priors), # define dataset
    chains=chains, # define number of chains
    cores=cores, # set number of cores
    iter=iter) # set number of iterations
}


# run the models with 4 different prior specifications
# prepare the data
dat <- prepare_groom_data("GroomDir_AllCertain.RDATA") # run the data loading function, which returns the list of data that ulam() needs
dir.create("output", showWarnings = FALSE) # create a folder for the results (no warning if it already exists)

# define parameters to check in the output
pars_check <- c("a","sigma_d","sigma_gr","Rho_gr","Rho_d","r_year","b_ibd","b_ped","b_kinline","b_sex1","b_sex2") # parameters to show in the precis table

# run the model once for each prior specification
for (nm in names(prior_specs)) { # loop through the names of all prior specifications (default, wide, pos, neg)
  
  message("Fitting GRO3 with prior spec: ", nm) # print a progress message to the console so you know which model is currently running
  fit <- fit_gro3(dat, prior_specs[[nm]]) # fit the model using the data and the one prior specification belonging to the current name
  
  # save the fitted model
  saveRDS(fit, file.path("output", paste0("GRO3_", nm, ".rds"))) # save only the model object (not the whole workspace) as GRO1_<name>.rds in the output folder
  
  # create trace plot
  pdf(file.path("output", paste0("traces_GRO3_", nm, ".pdf")), # open a pdf file named after the current prior specification
      width = 12, height = 8) # set the size of the pdf
  traceplot(fit, pars = c( # draw trace plots for the following parameters
    paste0("a[", seq(1,3,by = 1),"]"), # intercept per sex
    "sigma_d", # standard deviation of dyad random effects
    paste0("sigma_gr[", 1:4, "]"), # standard deviations of the 4 groomer/groomee random effects (sigma_gr[1] to sigma_gr[4])
    "Rho_gr[1,2]", # correlation between groomer and groomee random effects
    "Rho_d[1,2]", # correlation between the two dyadic random effects
    paste0("r_year[", 1:10, "]"), # random effects of year (years 1 to 10)
    paste0("b_ibd[", seq(1,3,by = 1),"]"), # slope of r_IBD per sex
    paste0("b_ped[", seq(1,3,by = 1),"]"), # slope of r_PED per sex
    paste0("b_kinline[", seq(1,5,by = 1),"]"), # intercepts of kinline
    paste0("b_sex1[", seq(1,2,by = 1),"]"), # intercepts of sex
    paste0("b_sex2[", seq(1,2,by = 1),"]") # intercepts of sex
  ))
  dev.off() # close the pdf file so it is written to disk
  
  # check output
  print(precis(fit, pars = pars_check, depth = 4)) # print the summary table (mean, sd, credible interval, n_eff, Rhat) for the chosen parameters; print() is needed because output inside a loop is not shown automatically
}

