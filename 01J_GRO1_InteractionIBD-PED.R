####################################################
### MODEL CODE FOR GRO1 WITH INTERACTION IBD*PED ###
####################################################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load functions
source("01A_GRO1_DataPrep.R") # defines prepare_groom_data()

# prepare the data
dat <- prepare_groom_data("GroomDir_AllCertain.RDATA") # run the data loading function, which returns the list of data that ulam() needs

# add an index variable for r_PED
e <- new.env() # create a separate environment so the global one stays clean
load("GroomDir_AllCertain.RDATA", envir = e) # load the data into the separate environment
dat$ped_idx = as.integer(data$ped_fac), # r_PED as index (factor)
stopifnot(length(dat$ped_idx) == length(dat$y)) # stop if the new column does not have one value per observation
rm(e) # remove the separate environment

# run ulam model
(starttime = Sys.time())
groom_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + b_ibd*ibd_sqrt # slope of r_IBD
    + b_ped*ped_sqrt # slope of r_PED
    + b_p_ibd[ped_idx]*ibd_sqrt # b_p_ibd is an offset of b_ibd per rPED class 
    + r_year[year_id] # random effect of year
    + gr[groomer_id,1] # random effect or groomer ID
    + gr[groomee_id,2] # random effect of groomee ID
    + b_kinline[kinline] # intercept of kinline
    + d[dyad_id,groomer_in_dyad] # random effect of dyad ID
    + gr[groomer_id,3]*ibd_sqrt # random slope r_IBD within groomer
    + gr[groomer_id,4]*ped_sqrt, # random slope r_PED within groomer

    a ~ normal(-5,1), # prior for intercept
    b_ibd ~ normal(0,0.5), # prior for b_ibd
    b_ped ~ normal(0,0.5), # prior for b_ped
    vector[n_ped]: b_p_ibd ~ normal(0, 0.25), # prior for b_p_ibd
    vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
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
    
  ) , 
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))


# save image with results
save.image("GRO1_InteractionIBD-PED.RDATA")

# check output
precis(groom_ulam,pars=c("a","sigma_d","sigma_gr","Rho_gr","Rho_d","r_year","b_ibd","b_ped","b_p_ibd","b_kinline"), depth=4)

# create trace plot
pdf(paste0("traces_GRO1_InteractionIBD-PED.pdf"), 
    width = 12, height = 8)
traceplot(groom_ulam, pars = c(
  "a",
  "sigma_d",
  "sigma_gr[1]",
  "sigma_gr[2]",
  "sigma_gr[3]",
  "sigma_gr[4]",
  "Rho_gr[1,2]",
  "Rho_d[1,2]",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  "b_ibd",
  "b_ped",
  paste0("b_p_ibd[", seq(1,9,by = 1),"]"),
  paste0("b_kinline[", seq(1,5,by = 1),"]")
))
dev.off()



