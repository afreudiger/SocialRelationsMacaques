###########################
### MODEL CODE FOR PRO3 ###
###########################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load data
load("Proximity_AllCertain.RDATA")

# prepare the data

# Create a single consistent ID mapping
# This ensures that individual A will always have the same index,
# no matter if it appears in id1 or id2
# This is important, so that the model identifies the individuals correctly,
# independent of their position within the dyad
# this vector needs to be created once and then used during data frame creation, to ensure that the IDs are matched with the same vector!
all_ids <- levels(factor(c(data$focal_id, data$partner_id)))

dat <- list(
  y = data$prox_count, # number of shared proximity scans
  logh = log(data$hrs_both_pres), # observation hours during which both individuals were present
  ibd_sqrt = data$ibd_sqrt, # r_IBD, sqrt-transformed
  ped_sqrt = data$ped_sqrt, # r_PED, sqrt-transformed
  kinline = as.integer(data$kinline), # kinline
  n_kinline = length(unique(data$kinline)), # number of unique kinlines in dataset
  dyad_sex = as.integer(data$dyad_sex), # sex combination of dyad
  n_dyadsex = length(unique(data$dyad_sex)), # number of unique dyadic sex combinations in dataset
  sex_id1 = as.integer(data$focal_sex), # sex of focal
  sex_id2 = as.integer(data$partner_sex), # sex of partner
  n_sex = length(unique(data$focal_sex)), # number of unique sexes in dataset
  year_id = as.integer(data$year_fac), # observation year as factor
  n_year = length(unique(data$year_fac)), # number of unique observation years in dataset
  id1 = match(data$focal_id, all_ids), # ID of focal
  id2 = match(data$partner_id, all_ids), # ID of partner
  dyad_id = as.integer(data$dyad_sorted), # ID of dyad (undirected)
  n_ids = length(all_ids), # number of unique IDs in dataset
  n_dyads = length(unique(data$dyad_sorted)) # number of unique dyad IDs in dataset
)


##### PRIOR FOR R_IBD AND R_PED: NORMAL(0,0.5)
# run ulam model
(starttime = Sys.time())
prox_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a[dyad_sex]  # intercept per sex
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
    vector[n_dyadsex]: b_ibd ~ normal(0,0.5), # prior for b_ibd
    vector[n_dyadsex]: b_ped ~ normal(0,0.5), # prior for b_ped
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
  data = dat, # define dataset
  chains = 4, # define number of chains
  cores = 4, # set number of cores
  iter = 3000 # set number of iterations
)


# save image with results
save.image("PRO1.RDATA")

# check output
precis(prox_ulam, pars=c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","b_sex1","b_sex2","r_year"), depth=4)

# create trace plot
pdf(paste0("traces_PRO3.pdf"), 
    width = 12, height = 8)
traceplot(prox_ulam, pars = c(
  paste0("a[", seq(1,3,by = 1),"]"),
  "sigma_dyad",
  "sigma_id",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  paste0("b_ibd[", seq(1,3,by = 1),"]"),
  paste0("b_ped[", seq(1,3,by = 1),"]"),
  paste0("b_kinline[", seq(1,4,by = 1),"]"),
  paste0("b_sex1[", seq(1,2,by = 1),"]"),
  paste0("b_sex2[", seq(1,2,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(0,5)
# run ulam model
(starttime = Sys.time())
prox_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a[dyad_sex]  # intercept per sex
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
    vector[n_dyadsex]: b_ibd ~ normal(0,5), # prior for b_ibd
    vector[n_dyadsex]: b_ped ~ normal(0,5), # prior for b_ped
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
  data = dat, # define dataset
  chains = 4, # define number of chains
  cores = 4, # set number of cores
  iter = 3000 # set number of iterations
)


# save image with results
save.image("PRO1_PRIOR0-5.RDATA")

# check output
precis(prox_ulam, pars=c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","b_sex1","b_sex2","r_year"), depth=4)

# create trace plot
pdf(paste0("traces_PRO3_PRIOR0-5.pdf"), 
    width = 12, height = 8)
traceplot(prox_ulam, pars = c(
  paste0("a[", seq(1,3,by = 1),"]"),
  "sigma_dyad",
  "sigma_id",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  paste0("b_ibd[", seq(1,3,by = 1),"]"),
  paste0("b_ped[", seq(1,3,by = 1),"]"),
  paste0("b_kinline[", seq(1,4,by = 1),"]"),
  paste0("b_sex1[", seq(1,2,by = 1),"]"),
  paste0("b_sex2[", seq(1,2,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(1,1)
# run ulam model
(starttime = Sys.time())
prox_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a[dyad_sex]  # intercept per sex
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
    vector[n_dyadsex]: b_ibd ~ normal(1,1), # prior for b_ibd
    vector[n_dyadsex]: b_ped ~ normal(1,1), # prior for b_ped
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
  data = dat, # define dataset
  chains = 4, # define number of chains
  cores = 4, # set number of cores
  iter = 3000 # set number of iterations
)


# save image with results
save.image("PRO1_PRIOR1-1.RDATA")

# check output
precis(prox_ulam, pars=c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","b_sex1","b_sex2","r_year"), depth=4)

# create trace plot
pdf(paste0("traces_PRO3_PRIOR1-1.pdf"), 
    width = 12, height = 8)
traceplot(prox_ulam, pars = c(
  paste0("a[", seq(1,3,by = 1),"]"),
  "sigma_dyad",
  "sigma_id",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  paste0("b_ibd[", seq(1,3,by = 1),"]"),
  paste0("b_ped[", seq(1,3,by = 1),"]"),
  paste0("b_kinline[", seq(1,4,by = 1),"]"),
  paste0("b_sex1[", seq(1,2,by = 1),"]"),
  paste0("b_sex2[", seq(1,2,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(-1,1)
# run ulam model
(starttime = Sys.time())
prox_ulam <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a[dyad_sex]  # intercept per sex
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
    vector[n_dyadsex]: b_ibd ~ normal(-1,1), # prior for b_ibd
    vector[n_dyadsex]: b_ped ~ normal(-1,1), # prior for b_ped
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
  data = dat, # define dataset
  chains = 4, # define number of chains
  cores = 4, # set number of cores
  iter = 3000 # set number of iterations
)


# save image with results
save.image("PRO1_PRIOR-1-1.RDATA")

# check output
precis(prox_ulam, pars=c("a","sigma_dyad","sigma_id","sigma_id_ibd","sigma_id_ped","b_ibd","b_ped","b_kinline","b_sex1","b_sex2","r_year"), depth=4)

# create trace plot
pdf(paste0("traces_PRO3_PRIOR-1-1.pdf"), 
    width = 12, height = 8)
traceplot(prox_ulam, pars = c(
  paste0("a[", seq(1,3,by = 1),"]"),
  "sigma_dyad",
  "sigma_id",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  paste0("b_ibd[", seq(1,3,by = 1),"]"),
  paste0("b_ped[", seq(1,3,by = 1),"]"),
  paste0("b_kinline[", seq(1,4,by = 1),"]"),
  paste0("b_sex1[", seq(1,2,by = 1),"]"),
  paste0("b_sex2[", seq(1,2,by = 1),"]")
))
dev.off()