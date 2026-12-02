# Loads the grooming data and returns the list that ulam() needs.
prepare_groom_data <- function(file = "GroomDir_AllCertain.RDATA") {

  # load into a separate environment so we don't dump objects into the global one
  e <- new.env()
  load(file, envir = e)
  data <- e$data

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

  dat
}
