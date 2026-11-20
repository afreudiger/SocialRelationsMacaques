################################################
### MODEL CODE FOR GRO1 FOR CROSS VALIDATION ###
################################################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load data
load("GroomDir_AllCertain.RDATA")


# MODEL: IBD + PED
# prepare the data
dat <- list(
  y = data$groom_dir, # directed grooming interactions
  logh = log(data$hrs_both_pres), # observation hours during which both individuals were present
  ibd_sqrt = data$ibd_sqrt, # r_IBD, sqrt-transformed
  ped_sqrt = data$ped_ext_sqrt, # r_PED, sqrt-transformed
  kinline = as.integer(data$kinline), # kinline
  n_kinline = length(unique(data$kinline)), # number of unique kinlines in dataset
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

# run ulam model
(starttime = Sys.time())
groom_ibd_ped <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + b_ibd*ibd_sqrt # slope of r_IBD
    + b_ped*ped_sqrt # slope of r_PED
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
  log_lik = T, # save log-likelihood to enable cross validation
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))





# MODEL: IBD
# prepare the data
dat <- list(
  y = data$groom_dir, # directed grooming interactions
  logh = log(data$hrs_both_pres), # observation hours during which both individuals were present
  ibd_sqrt = data$ibd_sqrt, # r_IBD, sqrt-transformed
  kinline = as.integer(data$kinline), # kinline
  n_kinline = length(unique(data$kinline)), # number of unique kinlines in dataset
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

# run ulam model
(starttime = Sys.time())
groom_ped <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + b_ibd*ibd_sqrt # slope of r_IBD
    + r_year[year_id] # random effect of year
    + gr[groomer_id,1] # random effect or groomer ID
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
    vector[3]:sigma_gr ~ half_normal(0,0.5), # set a weakly informative prior on the standard deviations (variances) of the 4 traits
    gq> matrix[3,3]:Rho_gr <<- Chol_to_Corr(L_Rho_gr), # reconstruct the readable correlation matrix from its Cholesky factor
    
    matrix[N_dyads,2]:d <-
      compose_noncentered(rep_vector(sigma_d,2), L_Rho_d, z), # combine scale, correlation, and standardised deviations to calculate actual dyadic effects
    matrix[2,N_dyads]:z ~ normal(0, 1), # assign a standard normal distribution to the standardised dyad matrix
    cholesky_factor_corr[2]:L_Rho_d ~ lkj_corr_cholesky(4), # set a regularising prior on the Cholesky factor of the dyadic correlation matrix
    sigma_d ~ exponential(1), # set an exponential prior on the dyadic standard deviation
    gq> matrix[2,2]:Rho_d <<- Chol_to_Corr(L_Rho_d) # reconstruct the readable 2x2 dyadic correlation matrix
    
  ) , 
  log_lik = T, # svae log-likelihood to enable cross validation
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))








# MODEL: PED
# prepare the data
dat <- list(
  y = data$groom_dir, # directed grooming interactions
  logh = log(data$hrs_both_pres), # observation hours during which both individuals were present
  ped_sqrt = data$ped_sqrt, # r_PED, sqrt-transformed
  kinline = as.integer(data$kinline), # kinline
  n_kinline = length(unique(data$kinline)), # number of unique kinlines in dataset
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

# run ulam model
(starttime = Sys.time())
groom_ped <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + b_ped*ped_sqrt # slope of r_IBD
    + r_year[year_id] # random effect of year
    + gr[groomer_id,1] # random effect or groomer ID
    + gr[groomee_id,2] # random effect of groomee ID
    + b_kinline[kinline] # intercept of kinline
    + d[dyad_id,groomer_in_dyad] # random effect of dyad ID
    + gr[groomer_id,3]*ped_sqrt, # random slope r_PED within groomer
    
    a ~ normal(-5,1), # prior for intercept
    b_ped ~ normal(0,0.5), # prior for b_ibd
    vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
    vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
    sigma_r ~ half_normal(0,0.5), # prior for sigma_r
    
    matrix[N_id,3]:gr <- 
      compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
    matrix[3,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
    cholesky_factor_corr[3]:L_Rho_gr ~ lkj_corr_cholesky(10), # set a regularising prior on the Cholesky factor of the correlation matrix
    vector[3]:sigma_gr ~ half_normal(0,0.5), # set a weakly informative prior on the standard deviations (variances) of the 4 traits
    gq> matrix[3,3]:Rho_gr <<- Chol_to_Corr(L_Rho_gr), # reconstruct the readable correlation matrix from its Cholesky factor
    
    matrix[N_dyads,2]:d <-
      compose_noncentered(rep_vector(sigma_d,2), L_Rho_d, z), # combine scale, correlation, and standardised deviations to calculate actual dyadic effects
    matrix[2,N_dyads]:z ~ normal(0, 1), # assign a standard normal distribution to the standardised dyad matrix
    cholesky_factor_corr[2]:L_Rho_d ~ lkj_corr_cholesky(4), # set a regularising prior on the Cholesky factor of the dyadic correlation matrix
    sigma_d ~ exponential(1), # set an exponential prior on the dyadic standard deviation
    gq> matrix[2,2]:Rho_d <<- Chol_to_Corr(L_Rho_d) # reconstruct the readable 2x2 dyadic correlation matrix
    
  ) , 
  log_lik = T, # svae log-likelihood to enable cross validation
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))











# MODEL: EMPTY
# prepare the data
dat <- list(
  y = data$groom_dir, # directed grooming interactions
  logh = log(data$hrs_both_pres), # observation hours during which both individuals were present
  kinline = as.integer(data$kinline), # kinline
  n_kinline = length(unique(data$kinline)), # number of unique kinlines in dataset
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

# run ulam model
(starttime = Sys.time())
groom_empty <- ulam(
  alist(
    y ~ poisson(lambda), # likelihood function for count data
    log(lambda) <- a  # intercept
    + logh # offset: observation effort
    + r_year[year_id] # random effect of year
    + gr[groomer_id,1] # random effect or groomer ID
    + gr[groomee_id,2] # random effect of groomee ID
    + b_kinline[kinline] # intercept of kinline
    + d[dyad_id,groomer_in_dyad], # random effect of dyad ID
    
    a ~ normal(-5,1), # prior for intercept
    b_ped ~ normal(0,0.5), # prior for b_ibd
    vector[n_kinline]: b_kinline ~ normal(0, 0.5), # prior for b_kinline
    vector[n_year]: r_year ~ normal(0,sigma_r), # prior for r_year
    sigma_r ~ half_normal(0,0.5), # prior for sigma_r
    
    matrix[N_id,2]:gr <- 
      compose_noncentered(sigma_gr, L_Rho_gr, z_gr), # combine scale, correlation, and standardised deviations to calculate the actual random effects
    matrix[2,N_id]:z_gr ~ normal(0,1), # assign a standard normal distribution to the standardised random effects matrix
    cholesky_factor_corr[2]:L_Rho_gr ~ lkj_corr_cholesky(10), # set a regularising prior on the Cholesky factor of the correlation matrix
    vector[2]:sigma_gr ~ half_normal(0,0.5), # set a weakly informative prior on the standard deviations (variances) of the 4 traits
    gq> matrix[2,2]:Rho_gr <<- Chol_to_Corr(L_Rho_gr), # reconstruct the readable correlation matrix from its Cholesky factor
    
    matrix[N_dyads,2]:d <-
      compose_noncentered(rep_vector(sigma_d,2), L_Rho_d, z), # combine scale, correlation, and standardised deviations to calculate actual dyadic effects
    matrix[2,N_dyads]:z ~ normal(0, 1), # assign a standard normal distribution to the standardised dyad matrix
    cholesky_factor_corr[2]:L_Rho_d ~ lkj_corr_cholesky(4), # set a regularising prior on the Cholesky factor of the dyadic correlation matrix
    sigma_d ~ exponential(1), # set an exponential prior on the dyadic standard deviation
    gq> matrix[2,2]:Rho_d <<- Chol_to_Corr(L_Rho_d) # reconstruct the readable 2x2 dyadic correlation matrix
    
  ) , 
  log_lik = T, # svae log-likelihood to enable cross validation
  data=dat, # define dataset
  chains=4, # define number of chains
  cores=4, # set number of cores
  iter = 2000) # set number of iterations
print((Sys.time()-starttime))


# run cross validation for all combinations
compare(groom_ibd_ped, groom_ibd, groom_ped, groom_empty, func = PSIS)


# save image with results
save.image("GRO1_CrossValidation.RDATA")




