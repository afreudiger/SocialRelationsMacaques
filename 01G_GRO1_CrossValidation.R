################################################
### MODEL CODE FOR GRO1 FOR CROSS VALIDATION ###
################################################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load data
source("01A_GRO1_DataPrep.R") # defines prepare_groom_data()

# save model code of the model with r_IBD and r_PED in function
fit_gro1_ibd_ped <- function(dat, chains = 4, cores = 4, iter = 2000) {
  ulam(
    alist(
      y ~ poisson(lambda), # likelihood function for count data
      log(lambda) <- a  # intercept
      + logh # offset: observation effort
      + b_ibd*ibd_sqrt # slope of r_IBD
      + b_ped*ped_sqrt # slope of r_PED
      + r_year[year_id] # random effect of year
      + gr[groomer_id,1] # random effect of groomer ID
      + gr[groomee_id,2] # random effect of groomee ID
      + b_kinline[kinline] # intercept of kinline
      + d[dyad_id,groomer_in_dyad] # random effect of dyad ID
      + gr[groomer_id,3]*ibd_sqrt # random slope r_IBD within groomer
      + gr[groomer_id,4]*ped_sqrt, # random slope r_PED within groomer

      a ~ normal(-5,1), # prior for intercept
      b_ibd ~ normal(0,0.5), # prior for b_ibd
      b_ped ~ normal(0,0.5), # prior for b_ped
      vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
      vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
      sigma_r ~ half_normal(0,0.5), # prior for sigma_r

      matrix[N_id,4]:gr <- 
        compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
      matrix[4,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
      cholesky_factor_corr[4]:L_Rho_gr ~ lkj_corr_cholesky(10), # set a regularising prior on the Cholesky factor of the correlation matrix
      vector[4]:sigma_gr ~ half_normal(0,0.5), # set a weakly informative prior on the standard deviations of the 4 random effects
      gq> matrix[4,4]:Rho_gr <<- Chol_to_Corr(L_Rho_gr), # reconstruct the readable correlation matrix from its Cholesky factor

      matrix[N_dyads,2]:d <-
        compose_noncentered(rep_vector(sigma_d,2), L_Rho_d, z), # combine scale, correlation, and standardised deviations to calculate actual dyadic effects
      matrix[2,N_dyads]:z ~ normal(0, 1), # assign a standard normal distribution to the standardised dyad matrix
      cholesky_factor_corr[2]:L_Rho_d ~ lkj_corr_cholesky(4), # set a regularising prior on the Cholesky factor of the dyadic correlation matrix
      sigma_d ~ exponential(1), # set an exponential prior on the dyadic standard deviation
      gq> matrix[2,2]:Rho_d <<- Chol_to_Corr(L_Rho_d) # reconstruct the readable 2x2 dyadic correlation matrix

    ), 
    log_lik=TRUE, # save log-likelihood to enable cross validation
    data=dat, # define dataset
    chains=chains, # define number of chains
    cores=cores, # set number of cores
    iter=iter) # set number of iterations
}

# save model code of the model with r_IBD only in function
fit_gro1_ibd <- function(dat, chains = 4, cores = 4, iter = 2000) {
  ulam(
    alist(
      y ~ poisson(lambda), # likelihood function for count data
      log(lambda) <- a  # intercept
      + logh # offset: observation effort
      + b_ibd*ibd_sqrt # slope of r_IBD
      + r_year[year_id] # random effect of year
      + gr[groomer_id,1] # random effect of groomer ID
      + gr[groomee_id,2] # random effect of groomee ID
      + b_kinline[kinline] # intercept of kinline
      + d[dyad_id,groomer_in_dyad] # random effect of dyad ID
      + gr[groomer_id,3]*ibd_sqrt, # random slope r_IBD within groomer
      
      a ~ normal(-5,1), # prior for intercept
      b_ibd ~ normal(0,0.5), # prior for b_ibd
      vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
      vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
      sigma_r ~ half_normal(0,0.5), # prior for sigma_r
      
      matrix[N_id,3]:gr <- 
        compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
      matrix[3,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
      cholesky_factor_corr[3]:L_Rho_gr ~ lkj_corr_cholesky(10), # set a regularising prior on the Cholesky factor of the correlation matrix
      vector[3]:sigma_gr ~ half_normal(0,0.5), # set a weakly informative prior on the standard deviations of the 3 random effects
      gq> matrix[3,3]:Rho_gr <<- Chol_to_Corr(L_Rho_gr), # reconstruct the readable correlation matrix from its Cholesky factor
      
      matrix[N_dyads,2]:d <-
        compose_noncentered(rep_vector(sigma_d,2), L_Rho_d, z), # combine scale, correlation, and standardised deviations to calculate actual dyadic effects
      matrix[2,N_dyads]:z ~ normal(0, 1), # assign a standard normal distribution to the standardised dyad matrix
      cholesky_factor_corr[2]:L_Rho_d ~ lkj_corr_cholesky(4), # set a regularising prior on the Cholesky factor of the dyadic correlation matrix
      sigma_d ~ exponential(1), # set an exponential prior on the dyadic standard deviation
      gq> matrix[2,2]:Rho_d <<- Chol_to_Corr(L_Rho_d) # reconstruct the readable 2x2 dyadic correlation matrix
      
    ), 
    log_lik=TRUE, # save log-likelihood to enable cross validation
    data=dat, # define dataset
    chains=chains, # define number of chains
    cores=cores, # set number of cores
    iter=iter) # set number of iterations
}

# save model code of the model with r_PED only in function
fit_gro1_ped <- function(dat, chains = 4, cores = 4, iter = 2000) {
  ulam(
    alist(
      y ~ poisson(lambda), # likelihood function for count data
      log(lambda) <- a  # intercept
      + logh # offset: observation effort
      + b_ped*ped_sqrt # slope of r_PED
      + r_year[year_id] # random effect of year
      + gr[groomer_id,1] # random effect of groomer ID
      + gr[groomee_id,2] # random effect of groomee ID
      + b_kinline[kinline] # intercept of kinline
      + d[dyad_id,groomer_in_dyad] # random effect of dyad ID
      + gr[groomer_id,3]*ped_sqrt, # random slope r_PED within groomer
      
      a ~ normal(-5,1), # prior for intercept
      b_ped ~ normal(0,0.5), # prior for b_ped
      vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
      vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
      sigma_r ~ half_normal(0,0.5), # prior for sigma_r
      
      matrix[N_id,3]:gr <- 
        compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
      matrix[3,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
      cholesky_factor_corr[3]:L_Rho_gr ~ lkj_corr_cholesky(10), # set a regularising prior on the Cholesky factor of the correlation matrix
      vector[3]:sigma_gr ~ half_normal(0,0.5), # set a weakly informative prior on the standard deviations of the 3 random effects
      gq> matrix[3,3]:Rho_gr <<- Chol_to_Corr(L_Rho_gr), # reconstruct the readable correlation matrix from its Cholesky factor
      
      matrix[N_dyads,2]:d <-
        compose_noncentered(rep_vector(sigma_d,2), L_Rho_d, z), # combine scale, correlation, and standardised deviations to calculate actual dyadic effects
      matrix[2,N_dyads]:z ~ normal(0, 1), # assign a standard normal distribution to the standardised dyad matrix
      cholesky_factor_corr[2]:L_Rho_d ~ lkj_corr_cholesky(4), # set a regularising prior on the Cholesky factor of the dyadic correlation matrix
      sigma_d ~ exponential(1), # set an exponential prior on the dyadic standard deviation
      gq> matrix[2,2]:Rho_d <<- Chol_to_Corr(L_Rho_d) # reconstruct the readable 2x2 dyadic correlation matrix
      
    ), 
    log_lik=TRUE, # save log-likelihood to enable cross validation
    data=dat, # define dataset
    chains=chains, # define number of chains
    cores=cores, # set number of cores
    iter=iter) # set number of iterations
}

# save model code of the model without r_IBD and r_PED in function
fit_gro1_empty <- function(dat, chains = 4, cores = 4, iter = 2000) {
  ulam(
    alist(
      y ~ poisson(lambda), # likelihood function for count data
      log(lambda) <- a  # intercept
      + logh # offset: observation effort
      + r_year[year_id] # random effect of year
      + gr[groomer_id,1] # random effect of groomer ID
      + gr[groomee_id,2] # random effect of groomee ID
      + b_kinline[kinline] # intercept of kinline
      + d[dyad_id,groomer_in_dyad], # random effect of dyad ID
      
      a ~ normal(-5,1), # prior for intercept
      vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
      vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
      sigma_r ~ half_normal(0,0.5), # prior for sigma_r
      
      matrix[N_id,2]:gr <- 
        compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
      matrix[2,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
      cholesky_factor_corr[2]:L_Rho_gr ~ lkj_corr_cholesky(10), # set a regularising prior on the Cholesky factor of the correlation matrix
      vector[2]:sigma_gr ~ half_normal(0,0.5), # set a weakly informative prior on the standard deviations of the 2 random effects
      gq> matrix[2,2]:Rho_gr <<- Chol_to_Corr(L_Rho_gr), # reconstruct the readable correlation matrix from its Cholesky factor
      
      matrix[N_dyads,2]:d <-
        compose_noncentered(rep_vector(sigma_d,2), L_Rho_d, z), # combine scale, correlation, and standardised deviations to calculate actual dyadic effects
      matrix[2,N_dyads]:z ~ normal(0, 1), # assign a standard normal distribution to the standardised dyad matrix
      cholesky_factor_corr[2]:L_Rho_d ~ lkj_corr_cholesky(4), # set a regularising prior on the Cholesky factor of the dyadic correlation matrix
      sigma_d ~ exponential(1), # set an exponential prior on the dyadic standard deviation
      gq> matrix[2,2]:Rho_d <<- Chol_to_Corr(L_Rho_d) # reconstruct the readable 2x2 dyadic correlation matrix
      
    ), 
    log_lik=TRUE, # save log-likelihood to enable cross validation
    data=dat, # define dataset
    chains=chains, # define number of chains
    cores=cores, # set number of cores
    iter=iter) # set number of iterations
}


# prepare the data (the same data for all four models, which is required for the comparison)
dat <- prepare_groom_data("GroomDir_AllCertain.RDATA") # run the data loading function, which returns the list of data that ulam() needs
dir.create("output", showWarnings = FALSE) # create a folder for the results (no warning if it already exists)

# MODEL: IBD + PED
message("Fitting GRO1 cross validation model: IBD + PED") # print a progress message to the console
(starttime = Sys.time())
groom_ibd_ped <- fit_gro1_ibd_ped(dat) # fit the model with r_IBD and r_PED
print((Sys.time()-starttime))
saveRDS(groom_ibd_ped, file.path("output", "GRO1_CV_ibd_ped.rds")) # save only the model object (not the whole workspace)

# MODEL: IBD
message("Fitting GRO1 cross validation model: IBD") # print a progress message to the console
(starttime = Sys.time())
groom_ibd <- fit_gro1_ibd(dat) # fit the model with r_IBD only
print((Sys.time()-starttime))
saveRDS(groom_ibd, file.path("output", "GRO1_CV_ibd.rds")) # save only the model object (not the whole workspace)

# MODEL: PED
message("Fitting GRO1 cross validation model: PED") # print a progress message to the console
(starttime = Sys.time())
groom_ped <- fit_gro1_ped(dat) # fit the model with r_PED only
print((Sys.time()-starttime))
saveRDS(groom_ped, file.path("output", "GRO1_CV_ped.rds")) # save only the model object (not the whole workspace)

# MODEL: EMPTY
message("Fitting GRO1 cross validation model: EMPTY") # print a progress message to the console
(starttime = Sys.time())
groom_empty <- fit_gro1_empty(dat) # fit the model without r_IBD and r_PED
print((Sys.time()-starttime))
saveRDS(groom_empty, file.path("output", "GRO1_CV_empty.rds")) # save only the model object (not the whole workspace)


# run cross validation for all combinations
comp <- compare(groom_ibd_ped, groom_ibd, groom_ped, groom_empty, func = PSIS) # compare the four models using PSIS
print(comp) # print the comparison table (PSIS, SE, difference to the best model, weight)
saveRDS(comp, file.path("output", "GRO1_CV_comparison.rds")) # save the comparison table
