####################################
### PRIOR PREDICTIVE SIMULATIONS ###
####################################

# NOTE: Editing of labels etc. was done in Inkscape

# R version 4.5.0



###### GROOMING
# load required library
library(rethinking) # v2.44
library(MASS) # v7.3-65

# set seed and number of simulations
set.seed(123)
n_sims <- 1000

# define range of r_IBD and r_PED
ibd_sqrt <- sqrt(runif(n_sims, 0, 0.6))
ped_sqrt <- sqrt(runif(n_sims, 0, 0.6))
# set observation effort to 1h
logh <- 0 

# define priors
a         <- rnorm(n_sims, -5, 1)
b_ibd     <- rnorm(n_sims, 0, 0.5)
b_ped     <- rnorm(n_sims, 0, 0.5)
# kinship is now an index; simulate one realisation of the vector's effect
b_kinline <- rnorm(n_sims, 0, 0.5) 

# priors on individual effects
# 1: groomer, 2: groomee, 3: slope r_IBD, 4: slope r_PED
sigma_gr <- matrix(abs(rnorm(n_sims * 4, 0, 0.5)), ncol = 4)
# approximate the LKJ(10) by assuming low correlation for simulation simplicity
# or draw from a standard normal to represent the combined effect
re_gr_sender   <- rnorm(n_sims, 0, sigma_gr[,1])
re_gr_receiver <- rnorm(n_sims, 0, sigma_gr[,2])
re_gr_ibd      <- rnorm(n_sims, 0, sigma_gr[,3]) * ibd_sqrt
re_gr_ped      <- rnorm(n_sims, 0, sigma_gr[,4]) * ped_sqrt

# priors on dyad effects
sigma_d  <- rexp(n_sims, 1)
# simulating the effect for "groomer_in_dyad" (one side of the dyad)
re_dyad  <- rnorm(n_sims, 0, sigma_d)

# priors on year effects
sigma_r  <- abs(rnorm(n_sims, 0, 0.5))
re_year  <- rnorm(n_sims, 0, sigma_r)

# combine the terms according to the ulam formula
log_lambda <- a + logh + 
  b_ibd * ibd_sqrt + 
  b_ped * ped_sqrt + 
  b_kinline + 
  re_year + 
  re_gr_sender + 
  re_gr_receiver + 
  re_dyad + 
  re_gr_ibd + 
  re_gr_ped

# exponentiate to push results on outcome scale
lambda <- exp(log_lambda)

# generate poisson counts
groom_counts <- rpois(n_sims, lambda)

# save output
save.image("GRO_PriorPred.RDATA")





###### PROXIMITY
# load required library
library(rethinking) # v2.44
library(MASS) # v7.3-65

# set seed and number of simulations
set.seed(123)
n_sims <- 1000

# define range of r_IBD and r_PED
ibd_sqrt <- sqrt(runif(n_sims, 0, 0.6))
ped_sqrt <- sqrt(runif(n_sims, 0, 0.6))
# set observation effort to 1h
logh <- 0  

# define priors
a         <- rnorm(n_sims, -5, 1)
b_ibd     <- rnorm(n_sims, 0, 0.5)
b_ped     <- rnorm(n_sims, 0, 0.5)
# kinship is now an index; simulate one realisation of the vector's effect
b_kinline <- rnorm(n_sims, 0, 0.5) 

# priors on dyad and individual effects
sigma_dyad   <- rexp(n_sims, 1)
sigma_id     <- rexp(n_sims, 1)
sigma_id_ibd <- rexp(n_sims, 1)
sigma_id_ped <- rexp(n_sims, 1)
sigma_r      <- abs(rnorm(n_sims, 0, 0.5)) # sigma_r ~ half_normal

# Realisations of random effects (approximating the 'stacking' in the model)
# multiply the sigma by a standard normal draw
re_year   <- rnorm(n_sims, 0, sigma_r)
re_dyad   <- rnorm(n_sims, 0, 1) * sigma_dyad
re_id     <- 0.5 * sigma_id * (rnorm(n_sims, 0, 1) + rnorm(n_sims, 0, 1))
re_id_ibd <- 0.5 * sigma_id_ibd * (rnorm(n_sims, 0, 0.25) * ibd_sqrt + rnorm(n_sims, 0, 0.25) * ibd_sqrt)
re_id_ped <- 0.5 * sigma_id_ped * (rnorm(n_sims, 0, 0.25) * ped_sqrt + rnorm(n_sims, 0, 0.25) * ped_sqrt)

# combine the terms according to the ulam formula
log_lambda <- a + logh + b_ibd*ibd_sqrt + b_ped*ped_sqrt + b_kinline + 
  re_year + re_dyad + re_id + re_id_ibd + re_id_ped
# exponentiate to push results on outcome scale
lambda <- exp(log_lambda)

# generate poisson counts
prox_counts <- rpois(n_sims, lambda)

save.image("PRO_PriorPred.RDATA")









###### PLOTTING
rm(list = ls())
load("GRO_PriorPred.RDATA")
load("PRO_PriorPred.RDATA")


pdf("GRO-PRO_PriorPred.pdf", 
    width = 8, height = 5)
par(mfrow = c(1, 2), mar = c(4,4.5,3,0))
simplehist(groom_counts, col = "#C5AE3C", lwd = 3,
           xlab="", ylab="", xaxt="n", yaxt="n", main = "grooming",
           xlim = c(0,20), ylim = c(0,1000), bty = "n")
axis(1, las = 1, lwd = 0, lwd.ticks = 1)
axis(2, las = 1, lwd = 0, lwd.ticks = 1)
mtext(1, text = "counts/hour", line = 2.5, cex = 1.2)
mtext(2, text = "density", line = 3, cex = 1.2)
box()

par(mar = c(4,3.5,3,1))
par(mfrow = c(1, 2), mar = c(4,4.5,3,0))
simplehist(prox_counts, col = "#C5AE3C", lwd = 3,
           xlab="", ylab="", xaxt="n", yaxt="n", main = "proximity",
           xlim = c(0,20), ylim = c(0,1000), bty = "n")
axis(1, las = 1, lwd = 0, lwd.ticks = 1)
axis(2, las = 1, lwd = 0, lwd.ticks = 1)
mtext(1, text = "counts/hour", line = 2.5, cex = 1.2)
mtext(2, text = "density", line = 3, cex = 1.2)
box()

dev.off()


