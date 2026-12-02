###########################
### MODEL CODE FOR PRO3 ###
###########################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load data
source("03C_PRO3_DataPrep.R")

# define different prior specifications for b_ibd and b_ped
prior_specs <- list(
  default = list(prior_b_mu =  0, prior_b_sd = 0.5),
  wide    = list(prior_b_mu =  0, prior_b_sd = 5),
  pos     = list(prior_b_mu =  1, prior_b_sd = 1),
  neg     = list(prior_b_mu = -1, prior_b_sd = 1)
)

# save model code in function
fit_pro3 <- function(dat, priors, chains = 4, cores = 4, iter = 3000) {
  ulam(
    alist(
      y ~ poisson(lambda), # likelihood function for count data
      log(lambda) <- a[dyad_sex]  # intercept per sex combination
      + logh # offset: observation effort
      + b_ibd[dyad_sex] * ibd_sqrt # slope of r_IBD, stratified by dyad sex
      + b_ped[dyad_sex] * ped_sqrt # slope of r_PED, stratified by dyad sex
      + b_sex1[sex_id1] + b_sex2[sex_id2] # intercepts for focal sex and partner sex
      + b_kinline[kinline] # intercept of kinline
      + r_year[year_id] # random effect of year
      + sigma_dyad*(r_d[dyad_id]) # symmetric random effect of dyad ID
      + 0.5*sigma_id*(r_id[id1] + r_id[id2]) # symmetric individual random effects for both members of the pair
      + 0.5*sigma_id_ibd*(r_id_ibd[id1] * ibd_sqrt + r_id_ibd[id2] * ibd_sqrt) # symmetric random slope r_IBD within individual IDs
      + 0.5*sigma_id_ped*(r_id_ped[id1] * ped_sqrt + r_id_ped[id2] * ped_sqrt), # symmetric random slope r_PED within individual IDs
      
      vector[n_dyadsex]: a ~ normal(-5, 1), # prior for intercept
      vector[n_dyadsex]: b_ibd ~ normal(prior_b_mu, prior_b_sd), # prior for b_ibd
      vector[n_dyadsex]: b_ped ~ normal(prior_b_mu, prior_b_sd), # prior for b_ped
      vector[n_sex]: b_sex1 ~ normal(0, 0.5), # prior for focal sex
      vector[n_sex]: b_sex2 ~ normal(0, 0.5), # prior for partner sex
      vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
      vector[n_dyads]: r_d ~ normal(0, 1), # standardized prior for dyadic random effects
      vector[n_ids]: r_id ~ normal(0, 1), # standardized prior for individual random effects
      vector[n_ids]: r_id_ibd ~ normal(0,0.25),   # standardized prior for individual-level r_IBD random slopes
      vector[n_ids]: r_id_ped ~ normal(0,0.25),   # standardized prior for individual-level r_PED random slopes
      sigma ~ exponential(1), # prior for unreferenced scale parameter
      sigma_dyad ~ exponential(1), # prior for dyadic standard deviation
      sigma_id ~ exponential(1), # prior for individual standard deviation
      sigma_id_ibd ~ exponential(2),          # conservative prior for the standard deviation of r_IBD random slopes
      sigma_id_ped ~ exponential(2),          # conservative prior for the standard deviation of r_PED random slopes
      vector[n_year]: r_year ~ normal(0, sigma_r), # prior for r_year
      sigma_r ~ half_normal(0,0.5) # prior for sigma_r
    ), 
    data=c(dat,priors), # define dataset
    chains=chains, # define number of chains
    cores=cores, # set number of cores
    iter=iter) # set number of iterations
}


# run the models with 4 different prior specifications
# prepare the data
dat <- prepare_prox_data("Proximity_AllCertain.RDATA") # run the data loading function, which returns the list of data that ulam() needs
dir.create("output", showWarnings = FALSE) # create a folder for the results (no warning if it already exists)

# define parameters to check in the output
pars_check <- c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","b_sex1","b_sex2","r_year") # parameters to show in the precis table

# run the model once for each prior specification
for (nm in names(prior_specs)) { # loop through the names of all prior specifications (default, wide, pos, neg)
  
  message("Fitting PRO3 with prior spec: ", nm) # print a progress message to the console so you know which model is currently running
  fit <- fit_pro3(dat, prior_specs[[nm]]) # fit the model using the data and the one prior specification belonging to the current name
  
  # save the fitted model
  saveRDS(fit, file.path("output", paste0("PRO3_", nm, ".rds"))) # save only the model object (not the whole workspace) as PRO3_<name>.rds in the output folder
  
  # create trace plot
  pdf(file.path("output", paste0("traces_PRO3_", nm, ".pdf")), # open a pdf file named after the current prior specification
      width = 12, height = 8) # set the size of the pdf
  traceplot(fit, pars = c( # draw trace plots for the following parameters
    paste0("a[", 1:3, "]"), # intercept per sex combination
    "sigma_dyad", # standard deviation of dyad random effects
    "sigma_id", # standard deviation of individual random effects
    paste0("r_year[", 1:10, "]"), # random effects of year (years 1 to 10)
    paste0("b_ibd[", 1:3, "]"), # slope of r_IBD per sex combination
    paste0("b_ped[", 1:3, "]"), # slope of r_PED per sex combination
    paste0("b_kinline[", 1:4, "]"), # intercepts of kinline (kinlines 1 to 4)
    paste0("b_sex1[", 1:2, "]"), # intercepts of focal sex
    paste0("b_sex2[", 1:2, "]") # intercepts of partner sex
  ))
  dev.off() # close the pdf file so it is written to disk
  
  # check output
  print(precis(fit, pars = pars_check, depth = 4)) # print the summary table (mean, sd, credible interval, n_eff, Rhat) for the chosen parameters; print() is needed because output inside a loop is not shown automatically
}
