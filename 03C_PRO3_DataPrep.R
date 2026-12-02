# Loads the grooming data and returns the list that ulam() needs.
prepare_prox_data <- function(file = "Proximity_AllCertain.RDATA") {

  # load into a separate environment so we don't dump objects into the global one
  e <- new.env()
  load(file, envir = e)
  data <- e$data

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
    sex_id1 = as.integer(data$groomer_sex), # sex of groomer
    sex_id2 = as.integer(data$groomee_sex), # sex of groomee
    n_sex = length(unique(data$groomer_sex)), # number of unique sexes in dataset
    year_id = as.integer(data$year_fac), # observation year as factor
    n_year = length(unique(data$year_fac)), # number of unique observation years in dataset
    id1 = match(data$focal_id, all_ids), # ID of focal
    id2 = match(data$partner_id, all_ids), # ID of partner
    dyad_id = as.integer(data$dyad_sorted), # ID of dyad (undirected)
    n_ids = length(all_ids), # number of unique IDs in dataset
    n_dyads = length(unique(data$dyad_sorted)) # number of unique dyad IDs in dataset
  )
  
  dat
}
