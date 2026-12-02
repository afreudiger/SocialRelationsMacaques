#########################################################
### PRIOR SENSITIVITY AND CONTRASTS FOR GRO1 AND PRO1 ###
#########################################################

# NOTE: Editing of labels etc. was done in Inkscape

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# define different prior specifications for b_ibd and b_ped
prior_specs <- list(
  default = list(prior_b_mu =  0, prior_b_sd = 0.5),
  wide    = list(prior_b_mu =  0, prior_b_sd = 5),
  pos     = list(prior_b_mu =  1, prior_b_sd = 1),
  neg     = list(prior_b_mu = -1, prior_b_sd = 1)
)

# define models and prior specifications
models <- c("GRO1","PRO1") # names of the models
spec_names <- names(prior_specs) # names of the prior specifications (default, wide, pos, neg)

# load data of GRO1 and PRO1 models
post_all <- list() # empty list to store the posterior samples of all models
for(m in models){ # loop through models
  for(s in spec_names){ # loop through prior specifications
    fit <- readRDS(file.path("output", paste0(m, "_", s, ".rds"))) # read the fitted model from the output folder
    post_all[[paste0(m, "_", s)]] <- extract.samples(fit) # extract posterior samples and store them under the name of model and prior specification
    rm(fit) # remove the fitted model to free memory
  }
}


###### SENSITIVITY PLOT
pdf("GRO1-PRO1_PriorSensitivity.pdf", 
    width = 8, height = 10)
par(mfrow = c(4, 4), mar = c(4, 0.5, 3, 0.5), oma = c(0, 4, 0, 0))
set.seed(1) # make the sampled prior distributions reproducible
# loop through different prior specifications
for(s in spec_names){
  
  # fetch prior specification
  prior_mu <- prior_specs[[s]]$prior_b_mu # mean of the prior
  prior_sd <- prior_specs[[s]]$prior_b_sd # standard deviation of the prior
  
  # define prior
  prior <- rnorm(1e4, prior_mu, prior_sd)
  
  # loop through models
  for(m in models){
    
    # fetch element
    post <- post_all[[paste0(m, "_", s)]]
    
    # loop through params
    for (p in c("ibd","ped")) { # r_IBD and r_PED
      
      # fetch posterior distribution of b_ibd or b_ped
      post_p <- post[[paste0("b_", p)]]
      # define label
      label <- paste0("b_", p, ": normal(", prior_mu, ", ", prior_sd, ")")
      # calculate the percentage of posterior draws below zero
      post_neg <- round(mean(post_p < 0)*100, 1)
      
      # define axis plotting parameters --> only left most panel should have labels
      show_ylab <- (m == "GRO1" & p == "ibd")
      # sample prior distribution
      d_prior <- density(prior)
      # sample posterior distribution
      d_post  <- density(post_p)
      # define limits for x-axis
      x_lim <- max(abs(range(d_prior$x, d_post$x)))
      
      # create empty plot panel
      plot(
        d_prior,
        main = label,
        ylab = "",
        xlab = "",
        las = 1,
        yaxt = "n", xaxt = "n", bty = "n",
        ylim = range(0, d_prior$y, d_post$y),
        xlim = c(-x_lim, x_lim),
        type = "n"
      )
      # add information on % of posterior draws below zero
      legend("topright", legend = paste0(post_neg,"%"), bty = "n")
      # add axis labels
      if(show_ylab) {
        axis(2, las = 1, cex.axis = 1.3, lwd = 0, lwd.ticks = 1)
      } else {
        axis(2, labels = FALSE, lwd = 0, lwd.ticks = 1)
      }
      axis(1, cex.axis = 1.3, lwd = 0, lwd.ticks = 1)
      # add axis text
      mtext(1, text = "estimate", line = 2.3)
      # only add y-axis text for left most panel
      if (show_ylab) {
        mtext(2, text = "density", line = 2.5, outer = TRUE)
      }
      # indicate zero-line
      abline(v = 0, col = "grey35", lty = 3)
      # add prior distribution
      curve(dnorm(x, prior_mu, prior_sd),
            lwd = 3, col = "#C5AE3C", add = TRUE)
      # add median of prior distribution
      abline(v = prior_mu, col = "#C5AE3C", lty = 2)
      # add posterior distribution
      lines(d_post, lwd = 3, col = "#2B562C")
      # add median of posterior distribution
      abline(v = median(post_p),  col = "#2B562C",  lty = 2)
      # add 89% credible interval
      ci_89 <- PI(post_p, prob = 0.89)
      lines(x = ci_89, y = c(0, 0), col = "#2B562C", lwd = 4)
      # add median of 89% credible interval
      points(x = median(post_p), y = 0, col = "#2B562C", pch = 19, cex = 1.5)
      # draw box
      box()
    }
  }
}

dev.off()





###### CONTRAST PLOT
# compute contrast of b_ibd and b_ped for GRO1 and PRO1 (default priors)
rel_cont <- lapply(models, function(m) post_all[[paste0(m, "_default")]]$b_ibd - post_all[[paste0(m, "_default")]]$b_ped)
names(rel_cont) <- models # name the contrasts after the models
# calculate percentage of contrast below 0
below0 <- sapply(rel_cont, function(x) round(mean(x < 0), 3)*100)
# calculate percentage of contrast above 0
above0 <- 100 - below0

# save plotting code for one contrast panel in function
plot_contrast <- function(contrast, below0, above0, title) {
  # set up empty plot
  plot(contrast, ylab = "", xlab = "", las = 1, yaxt = "n", xaxt = "n", bty = "n",
       ylim = c(0,0.8), xlim = c(-3,3), type = "n", cex.axis = 1, main = title)
  # add median line of contrast distribution
  abline(v = median(contrast), col = "#2B562C", lty = 2)
  # add white rectangles to make percentages visible
  rect(xleft = -0.3, ybottom = -0.012, xright = 0.3, ytop = 0.125, col = "white", border = NA)
  # add zero-line
  abline(v = 0, col = "grey35", lty = 3)
  # add contrast distribution
  dens(contrast,lwd=3,col="#2B562C",add = T)
  # add labels for reference
  mtext(expression("r"["IBD"] > "r"["PED"]), side = 3, line = -1.1, adj = 0.98, cex = 0.8)
  mtext(expression("r"["PED"] > "r"["IBD"]), side = 3, line = -1.1, adj = 0.02, cex = 0.8)
  # add percentage below zero
  text(x = -0.2, y = 0, labels = paste0(below0, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add percentage above 0
  text(x = 0.2, y = 0, labels = paste0(above0, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add axis labels
  axis(1, lwd = 0, lwd.ticks = 1)
  axis(2, las = 1, lwd = 0, lwd.ticks = 1)
  mtext(1, text = "contrast", line = 2.3, cex = 1.2)
  mtext(2, text = "density", line = 3.2, cex = 1.2)
  # draw box
  box()
}

pdf("GRO1-PRO1_ContrastIBD-PED.pdf", 
    width = 8, height = 3.5)
par(mfrow = c(1,2), mar = c(4,4.5,3,0), oma = c(0,0,2,0))
# plot contrast of GRO1
plot_contrast(rel_cont[["GRO1"]], below0[["GRO1"]], above0[["GRO1"]], title = "grooming")

par(mar = c(4,1.5,3,3))
# plot contrast of PRO1
plot_contrast(rel_cont[["PRO1"]], below0[["PRO1"]], above0[["PRO1"]], title = "proximity")

dev.off()
