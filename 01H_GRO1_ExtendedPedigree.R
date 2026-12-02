##################################################
### MODEL CODE FOR GRO1 WITH EXTENDED PEDIGREE ###
##################################################

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load functions
source("01A_GRO1_DataPrep.R") # defines prepare_groom_data()
source("01B_GRO1_Model.R") # defines prior_specs and fit_gro1()

# prepare the data
dat <- prepare_groom_data("GroomDir_AllCertain.RDATA") # run the data loading function, which returns the list of data that ulam() needs

# replace r_PED by the r_PED based on the extended pedigree
e <- new.env() # create a separate environment so the global one stays clean
load("GroomDir_AllCertain.RDATA", envir = e) # load the data into the separate environment
dat$ped_sqrt <- e$data$ped_ext_sqrt # r_PED (extended pedigree), sqrt-transformed
stopifnot(length(dat$ped_sqrt) == length(dat$y)) # stop if the new column does not have one value per observation
rm(e) # remove the separate environment


##### PRIOR FOR R_IBD AND R_PED: NORMAL(0,0.5)
# run ulam model
dir.create("output", showWarnings = FALSE) # create a folder for the results (no warning if it already exists)
(starttime = Sys.time())
fit <- fit_gro1(dat, prior_specs[["default"]]) # fit the model using the data and the default prior specification
print((Sys.time()-starttime))

# save the fitted model
saveRDS(fit, file.path("output", "GRO1_ExtendedPedigree_default.rds")) # save only the model object (not the whole workspace)

# check output
precis(fit, pars=c("a","sigma_d","sigma_gr","Rho_gr","Rho_d","r_year","b_ibd","b_ped","b_kinline"), depth=4) # summary table for the chosen parameters

# create trace plot
pdf("traces_GRO1_ExtendedPedigree.pdf", # open a pdf file for the trace plots
    width = 12, height = 8) # set the size of the pdf
traceplot(fit, pars = c( # draw trace plots for the following parameters
  "a", # intercept
  "sigma_d", # standard deviation of dyad random effects
  paste0("sigma_gr[", 1:4, "]"), # standard deviations of the 4 groomer random effects
  "Rho_gr[1,2]", # correlation between groomer and groomee intercepts
  "Rho_d[1,2]", # correlation between the two dyadic random effects
  paste0("r_year[", 1:10, "]"), # random effects of year (years 1 to 10)
  "b_ibd", # slope of r_IBD
  "b_ped", # slope of r_PED
  paste0("b_kinline[", 1:5, "]") # intercepts of kinline (kinlines 1 to 5)
))
dev.off() # close the pdf file so it is written to disk
