###########################
### MODEL CODE FOR PRO1 ###
###########################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load data
# load data
source("01C_PRO1_DataPrep.R")

# define different prior specifications for b_ibd and b_ped
prior_specs <- list(
  default = list(prior_b_mu =  0, prior_b_sd = 0.5),
  wide    = list(prior_b_mu =  0, prior_b_sd = 5),
  pos     = list(prior_b_mu =  1, prior_b_sd = 1),
  neg     = list(prior_b_mu = -1, prior_b_sd = 1)
)

# save model code in function
fit_pro1 <- function(dat, priors, chains = 4, cores = 4, iter = 2000, ...) {
  ulam(
    alist(
      y ~ poisson(lambda), # likelihood function for count data
      log(lambda) <- a  # intercept
      + logh # offset: observation effort
      + b_ibd*ibd_sqrt # slope of r_IBD
      + b_ped*ped_sqrt # slope of r_PED
      + b_kinline[kinline] # intercept of kinline
      + r_year[year_id] # random effect of year
      + sigma_dyad*(r_d[dyad_id]) # symmetric random effect of dyad ID
      + 0.5*sigma_id*(r_id[id1] + r_id[id2]) # symmetric individual random effects for both members of the pair
      + 0.5*sigma_id_ibd*(r_id_ibd[id1] * ibd_sqrt + r_id_ibd[id2] * ibd_sqrt) # symmetric random slope r_IBD within individual IDs
      + 0.5*sigma_id_ped*(r_id_ped[id1] * ped_sqrt + r_id_ped[id2] * ped_sqrt), # symmetric random slope r_PED within individual IDs

      a ~ normal(-5, 1), # prior for intercept
      b_ibd ~ normal(prior_b_mu, prior_b_sd), # prior for b_ibd
      b_ped ~ normal(prior_b_mu, prior_b_sd), # prior for b_ped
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
dat <- prepare_groom_data("Proximity_AllCertain.RDATA") # run the data loading function, which returns the list of data that ulam() needs
dir.create("output", showWarnings = FALSE) # create a folder for the results (no warning if it already exists)

# define parameters to check in the output
pars_check <- c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","r_year","b_ibd","b_ped","b_kinline") # parameters to show in the precis table

# run the model once for each prior specification
for (nm in names(prior_specs)) { # loop through the names of all prior specifications (default, wide, pos, neg)
  
  message("Fitting PRO1 with prior spec: ", nm) # print a progress message to the console so you know which model is currently running
  fit <- fit_pro1(dat, prior_specs[[nm]]) # fit the model using the data and the one prior specification belonging to the current name
  
  # save the fitted model
  saveRDS(fit, file.path("output", paste0("PRO1_", nm, ".rds"))) # save only the model object (not the whole workspace) as GRO1_<name>.rds in the output folder
  
  # create trace plot
  pdf(file.path("output", paste0("traces_PRO1_", nm, ".pdf")), # open a pdf file named after the current prior specification
      width = 12, height = 8) # set the size of the pdf
  traceplot(fit, pars = c( # draw trace plots for the following parameters
    "a", # intercept
    "sigma_dyad", # standard deviation of dyad random effects
    "sigma_id", # standard deviations of the individual random effects
    "sigma_id_ibd", # standard deviations of the ibd random slopes
    "sigma_id_ped", # standard deviations of the ped random slopes
    paste0("r_year[", 1:10, "]"), # random effects of year (years 1 to 10)
    "b_ibd", # slope of r_IBD
    "b_ped", # slope of r_PED
    paste0("b_kinline[", 1:5, "]") # intercepts of kinline (kinlines 1 to 5)
  ))
  dev.off() # close the pdf file so it is written to disk
  
  # check output
  print(precis(fit, pars = pars_check, depth = 4)) # print the summary table (mean, sd, credible interval, n_eff, Rhat) for the chosen parameters; print() is needed because output inside a loop is not shown automatically
}

##### PRIOR FOR R_IBD AND R_PED: NORMAL(0,0.5)
# run ulam model
(starttime = Sys.time())
prox_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + b_ibd*ibd_sqrt # slope of r_IBD
    + b_ped*ped_sqrt # slope of r_PED
    + b_kinline[kinline] # intercept of kinline
    + r_year[year_id] # random effect of year
    + sigma_dyad*(r_d[dyad_id]) # symmetric random effect of dyad ID
    + 0.5*sigma_id*(r_id[id1] + r_id[id2]) # symmetric individual random effects for both members of the pair
    + 0.5*sigma_id_ibd*(r_id_ibd[id1] * ibd_sqrt + r_id_ibd[id2] * ibd_sqrt) # symmetric random slope r_IBD within individual IDs
    + 0.5*sigma_id_ped*(r_id_ped[id1] * ped_sqrt + r_id_ped[id2] * ped_sqrt), # symmetric random slope r_PED within individual IDs

    a ~ normal(-5, 1), # prior for intercept
    b_ibd ~ normal(0,0.5), # prior for b_ibd
    b_ped ~ normal(0,0.5), # prior for b_ped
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
  data = dat, # define dataset
  chains = 4, # define number of chains
  cores = 4, # set number of cores
  iter = 2000 # set number of iterations
)
print((Sys.time()-starttime))


# save image with results
save.image("PRO1.RDATA")

# check output
precis(prox_ulam, pars=c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","r_year"), depth=4)

# create trace plot
pdf(paste0("traces_PRO1.pdf"), 
    width = 12, height = 8)
traceplot(prox_ulam, pars = c(
  "a",
  "sigma_dyad",
  "sigma_id",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  "b_ibd",
  "b_ped",
  paste0("b_kinline[", seq(1,5,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(0,5)
# run ulam model
(starttime = Sys.time())
prox_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + b_ibd*ibd_sqrt # slope of r_IBD
    + b_ped*ped_sqrt # slope of r_PED
    + b_kinline[kinline] # intercept of kinline
    + r_year[year_id] # random effect of year
    + sigma_dyad*(r_d[dyad_id]) # symmetric random effect of dyad ID
    + 0.5*sigma_id*(r_id[id1] + r_id[id2]) # symmetric individual random effects for both members of the pair
    + 0.5*sigma_id_ibd*(r_id_ibd[id1] * ibd_sqrt + r_id_ibd[id2] * ibd_sqrt) # symmetric random slope r_IBD within individual IDs
    + 0.5*sigma_id_ped*(r_id_ped[id1] * ped_sqrt + r_id_ped[id2] * ped_sqrt), # symmetric random slope r_PED within individual IDs
    
    a ~ normal(-5, 1), # prior for intercept
    b_ibd ~ normal(0,5), # prior for b_ibd
    b_ped ~ normal(0,5), # prior for b_ped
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
  data = dat, # define dataset
  chains = 4, # define number of chains
  cores = 4, # set number of cores
  iter = 2000 # set number of iterations
)
print((Sys.time()-starttime))


# save image with results
save.image("PRO1_PRIOR0-5.RDATA")

# check output
precis(prox_ulam, pars=c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","r_year"), depth=4)

# create trace plot
pdf(paste0("traces_PRO1_PRIOR0-5.pdf"), 
    width = 12, height = 8)
traceplot(prox_ulam, pars = c(
  "a",
  "sigma_dyad",
  "sigma_id",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  "b_ibd",
  "b_ped",
  paste0("b_kinline[", seq(1,5,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(1,1)
# run ulam model
(starttime = Sys.time())
prox_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + b_ibd*ibd_sqrt # slope of r_IBD
    + b_ped*ped_sqrt # slope of r_PED
    + b_kinline[kinline] # intercept of kinline
    + r_year[year_id] # random effect of year
    + sigma_dyad*(r_d[dyad_id]) # symmetric random effect of dyad ID
    + 0.5*sigma_id*(r_id[id1] + r_id[id2]) # symmetric individual random effects for both members of the pair
    + 0.5*sigma_id_ibd*(r_id_ibd[id1] * ibd_sqrt + r_id_ibd[id2] * ibd_sqrt) # symmetric random slope r_IBD within individual IDs
    + 0.5*sigma_id_ped*(r_id_ped[id1] * ped_sqrt + r_id_ped[id2] * ped_sqrt), # symmetric random slope r_PED within individual IDs
    
    a ~ normal(-5, 1), # prior for intercept
    b_ibd ~ normal(1,1), # prior for b_ibd
    b_ped ~ normal(1,1), # prior for b_ped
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
  data = dat, # define dataset
  chains = 4, # define number of chains
  cores = 4, # set number of cores
  iter = 2000 # set number of iterations
)
print((Sys.time()-starttime))


# save image with results
save.image("PRO1_PRIOR1-1.RDATA")

# check output
precis(prox_ulam, pars=c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","r_year"), depth=4)

# create trace plot
pdf(paste0("traces_PRO1_PRIOR1-1.pdf"), 
    width = 12, height = 8)
traceplot(prox_ulam, pars = c(
  "a",
  "sigma_dyad",
  "sigma_id",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  "b_ibd",
  "b_ped",
  paste0("b_kinline[", seq(1,5,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(-1,1)
# run ulam model
(starttime = Sys.time())
prox_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + b_ibd*ibd_sqrt # slope of r_IBD
    + b_ped*ped_sqrt # slope of r_PED
    + b_kinline[kinline] # intercept of kinline
    + r_year[year_id] # random effect of year
    + sigma_dyad*(r_d[dyad_id]) # symmetric random effect of dyad ID
    + 0.5*sigma_id*(r_id[id1] + r_id[id2]) # symmetric individual random effects for both members of the pair
    + 0.5*sigma_id_ibd*(r_id_ibd[id1] * ibd_sqrt + r_id_ibd[id2] * ibd_sqrt) # symmetric random slope r_IBD within individual IDs
    + 0.5*sigma_id_ped*(r_id_ped[id1] * ped_sqrt + r_id_ped[id2] * ped_sqrt), # symmetric random slope r_PED within individual IDs
    
    a ~ normal(-5, 1), # prior for intercept
    b_ibd ~ normal(-1,1), # prior for b_ibd
    b_ped ~ normal(-1,1), # prior for b_ped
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
  data = dat, # define dataset
  chains = 4, # define number of chains
  cores = 4, # set number of cores
  iter = 2000 # set number of iterations
)
print((Sys.time()-starttime))


# save image with results
save.image("PRO1_PRIOR-1-1.RDATA")

# check output
precis(prox_ulam, pars=c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","r_year"), depth=4)

# create trace plot
pdf(paste0("traces_PRO1_PRIOR-1-1.pdf"), 
    width = 12, height = 8)
traceplot(prox_ulam, pars = c(
  "a",
  "sigma_dyad",
  "sigma_id",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  "b_ibd",
  "b_ped",
  paste0("b_kinline[", seq(1,5,by = 1),"]")
))
dev.off()
