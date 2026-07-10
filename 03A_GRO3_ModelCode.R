###########################
### MODEL CODE FOR GRO3 ###
###########################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load data
load("GroomDir_AllCertain.RDATA")

# prepare the data
# prepare the data
dat <- list(
  y = data$groom_dir, # directed grooming interactions
  logh = log(data$hrs_both_pres), # observation hours during which both individuals were present
  ibd_sqrt = data$ibd_sqrt, # r_IBD, sqrt-transformed
  ped_sqrt = data$ped_sqrt, # r_PED, sqrt-transformed
  kinline = as.integer(data$kinline), # kinline
  n_kinline = length(unique(data$kinline)), # number of unique kinlines in dataset
  dyad_sex = as.integer(data$dyad_sex), # sex combination of dyad
  n_dyadsex = length(unique(data$dyad_sex)), # number of unique dyadic sex combinations in dataset
  sex_id1 = as.integer(data$groomer_sex), # sex of groomer
  sex_id2 = as.integer(data$groomee_sex), # sex of groomee
  n_sex = length(unique(data$groomer_sex)), # number of unique sexes in dataset
  year_id = as.integer(data$year_fac), # observation year as factor
  n_year = length(unique(data$year_fac)), # number of unique observation years in dataset
  groomer_id = as.integer(data$groomer_id), # ID of groomer
  groomee_id = as.integer(data$groomee_id), # ID of groomee
  dyad_id = as.integer(data$dyad_sorted), # ID of dyad (undirected)
  N_id = length(unique(data$groomer_id)) # number of unique IDs in dataset
)

pos_in_dyad <- rep(NA,length(dat$y)) # initialise an empty vector of NAs with the same length as the outcome data to store positions (1 or 2)
dyad_str <- as.character(data$dyad_sorted) # ensure the sorted dyad IDs are treated as characters so they can be split textually
for ( i in 1:length(pos_in_dyad) ) { # loop through every single observation in dataset
  dds <- strsplit(dyad_str[i],"_")[[1]] # split the dyad string at the underscore. dds[1] becomes the first ID, dds[2] becomes the second ID
  ids <- as.character(data$groomer_id[i]) # get the ID of the current actor (the groomer) for this specific row and convert it to a string
  if ( ids == dds[1] ) { # check if the current groomer matches the ID that was sorted into the FIRST position of the dyad
    pos_in_dyad[i] <- 1 # if yes, assign them to position 1 for this row
  } else {
    pos_in_dyad[i] <- 2 # if no, assign them to position 2
  }
}

dat$groomer_in_dyad <- pos_in_dyad # assign the newly calculated position vector (1 or 2) as a new column in your main data frame
dat$N_dyads <- length(unique(dat$dyad_id)) # number of unique dyad IDs in dataset


##### PRIOR FOR R_IBD AND R_PED: NORMAL(0,0.5)
# run ulam model
(starttime = Sys.time())
groom_ulam <- ulam(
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
    vector[n_dyadsex]: b_ibd ~ normal(0,0.5), # prior for b_ibd
    vector[n_dyadsex]: b_ped ~ normal(0,0.5), # prior for b_ped
    vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
    vector[n_sex]: b_sex1 ~ normal(0, 0.5), # prior for groomer sex
    vector[n_sex]: b_sex2 ~ normal(0, 0.5), # prior for groomee sex
    vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
    sigma_r ~ half_normal(0,0.5), # prior for sigma_r

    matrix[N_id,4]:gr <- 
      compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
    matrix[Ngr,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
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
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))


# save image with results
save.image("GRO3.RDATA")

# check output
precis(groom_ulam,pars=c("a","sigma_d","sigma_gr","Rho_gr","Rho_d","r_year","b_ibd","b_ped","b_kinline","b_sex1","b_sex2"),depth=4)

# create trace plot
pdf(paste0("traces_GRO3.pdf"), 
    width = 12, height = 8)
traceplot(groom_ulam, pars = c(
  paste0("a[", seq(1,3,by = 1),"]"),
  "sigma_d",
  "sigma_gr[1]",
  "sigma_gr[2]",
  "sigma_gr[3]",
  "sigma_gr[4]",
  "Rho_gr[1,2]",
  "Rho_d[1,2]",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  paste0("b_ibd[", seq(1,3,by = 1),"]"),
  paste0("b_ped[", seq(1,3,by = 1),"]"),
  paste0("b_kinline[", seq(1,5,by = 1),"]"),
  paste0("b_sex1[", seq(1,2,by = 1),"]"),
  paste0("b_sex2[", seq(1,2,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(0,5)
# run ulam model
(starttime = Sys.time())
groom_ulam <- ulam(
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
    vector[n_dyadsex]: b_ibd ~ normal(0,5), # prior for b_ibd
    vector[n_dyadsex]: b_ped ~ normal(0,5), # prior for b_ped
    vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
    vector[n_sex]: b_sex1 ~ normal(0, 0.5), # prior for groomer sex
    vector[n_sex]: b_sex2 ~ normal(0, 0.5), # prior for groomee sex
    vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
    sigma_r ~ half_normal(0,0.5), # prior for sigma_r
    
    matrix[N_id,4]:gr <- 
      compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
    matrix[Ngr,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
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
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))


# save image with results
save.image("GRO3_PRIOR0-5.RDATA")

# check output
precis(groom_ulam,pars=c("a","sigma_d","sigma_gr","Rho_gr","Rho_d","r_year","b_ibd","b_ped","b_kinline","b_sex1","b_sex2"),depth=4)

# create trace plot
pdf(paste0("traces_GRO3_PRIOR0-5.pdf"), 
    width = 12, height = 8)
traceplot(groom_ulam, pars = c(
  paste0("a[", seq(1,3,by = 1),"]"),
  "sigma_d",
  "sigma_gr[1]",
  "sigma_gr[2]",
  "sigma_gr[3]",
  "sigma_gr[4]",
  "Rho_gr[1,2]",
  "Rho_d[1,2]",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  paste0("b_ibd[", seq(1,3,by = 1),"]"),
  paste0("b_ped[", seq(1,3,by = 1),"]"),
  paste0("b_kinline[", seq(1,5,by = 1),"]"),
  paste0("b_sex1[", seq(1,2,by = 1),"]"),
  paste0("b_sex2[", seq(1,2,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(1,1)
# run ulam model
(starttime = Sys.time())
groom_ulam <- ulam(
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
    vector[n_dyadsex]: b_ibd ~ normal(1,1), # prior for b_ibd
    vector[n_dyadsex]: b_ped ~ normal(1,1), # prior for b_ped
    vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
    vector[n_sex]: b_sex1 ~ normal(0, 0.5), # prior for groomer sex
    vector[n_sex]: b_sex2 ~ normal(0, 0.5), # prior for groomee sex
    vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
    sigma_r ~ half_normal(0,0.5), # prior for sigma_r
    
    matrix[N_id,4]:gr <- 
      compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
    matrix[Ngr,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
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
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))


# save image with results
save.image("GRO3_PRIOR1-1.RDATA")

# check output
precis(groom_ulam,pars=c("a","sigma_d","sigma_gr","Rho_gr","Rho_d","r_year","b_ibd","b_ped","b_kinline","b_sex1","b_sex2"),depth=4)

# create trace plot
pdf(paste0("traces_GRO3_PRIOR1-1.pdf"), 
    width = 12, height = 8)
traceplot(groom_ulam, pars = c(
  paste0("a[", seq(1,3,by = 1),"]"),
  "sigma_d",
  "sigma_gr[1]",
  "sigma_gr[2]",
  "sigma_gr[3]",
  "sigma_gr[4]",
  "Rho_gr[1,2]",
  "Rho_d[1,2]",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  paste0("b_ibd[", seq(1,3,by = 1),"]"),
  paste0("b_ped[", seq(1,3,by = 1),"]"),
  paste0("b_kinline[", seq(1,5,by = 1),"]"),
  paste0("b_sex1[", seq(1,2,by = 1),"]"),
  paste0("b_sex2[", seq(1,2,by = 1),"]")
))
dev.off()





##### PRIOR FOR R_IBD AND R_PED: NORMAL(-1,1)
# run ulam model
(starttime = Sys.time())
groom_ulam <- ulam(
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
    vector[n_dyadsex]: b_ibd ~ normal(-1,1), # prior for b_ibd
    vector[n_dyadsex]: b_ped ~ normal(-1,1), # prior for b_ped
    vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
    vector[n_sex]: b_sex1 ~ normal(0, 0.5), # prior for groomer sex
    vector[n_sex]: b_sex2 ~ normal(0, 0.5), # prior for groomee sex
    vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
    sigma_r ~ half_normal(0,0.5), # prior for sigma_r
    
    matrix[N_id,4]:gr <- 
      compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
    matrix[Ngr,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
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
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))


# save image with results
save.image("GRO3_PRIOR-1-1.RDATA")

# check output
precis(groom_ulam,pars=c("a","sigma_d","sigma_gr","Rho_gr","Rho_d","r_year","b_ibd","b_ped","b_kinline","b_sex1","b_sex2"),depth=4)

# create trace plot
pdf(paste0("traces_GRO3_PRIOR-1-1.pdf"), 
    width = 12, height = 8)
traceplot(groom_ulam, pars = c(
  paste0("a[", seq(1,3,by = 1),"]"),
  "sigma_d",
  "sigma_gr[1]",
  "sigma_gr[2]",
  "sigma_gr[3]",
  "sigma_gr[4]",
  "Rho_gr[1,2]",
  "Rho_d[1,2]",
  paste0("r_year[", seq(1,10,by = 1),"]"),
  paste0("b_ibd[", seq(1,3,by = 1),"]"),
  paste0("b_ped[", seq(1,3,by = 1),"]"),
  paste0("b_kinline[", seq(1,5,by = 1),"]"),
  paste0("b_sex1[", seq(1,2,by = 1),"]"),
  paste0("b_sex2[", seq(1,2,by = 1),"]")
))
dev.off()