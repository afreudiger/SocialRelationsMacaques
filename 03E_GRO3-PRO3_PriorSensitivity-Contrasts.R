#########################################################
### PRIOR SENSITIVITY AND CONTRASTS FOR GRO3 AND PRO3 ###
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
models <- c("GRO3","PRO3") # names of the models
spec_names <- names(prior_specs) # names of the prior specifications (default, wide, pos, neg)

# load data of GRO3 and PRO3 models
post_all <- list() # empty list to store the posterior samples of all models
for(m in models){ # loop through models
  for(s in spec_names){ # loop through prior specifications
    fit <- readRDS(file.path("output", paste0(m, "_", s, ".rds"))) # read the fitted model from the output folder
    post_all[[paste0(m, "_", s)]] <- extract.samples(fit) # extract posterior samples and store them under the name of model and prior specification
    rm(fit) # remove the fitted model to free memory
  }
}

# create index of dyad sex-stratifications
strat_index <- data.frame(code = c(1,2,3),
                          label = c("female","mixed","male"))


###### SENSITIVITY PLOT
set.seed(1) # make the sampled prior distributions reproducible
pdf("GRO3-PRO3_PriorSensitivity.pdf", 
    width = 8, height = 10) 
# loop through each stratification
for(i in strat_index$code){
  par(mfrow = c(4, 4), mar = c(4, 0.5, 3, 0.5), oma = c(0, 4, 0, 0))
  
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
        
        # fetch posterior distribution of b_ibd or b_ped within the current dyad sex combination
        post_p <- post[[paste0("b_", p)]][, i]
        # define label
        label <- paste0("b_", p, ": normal(", prior_mu, ", ", prior_sd, ")")
        # calculate the percentage of posterior draws below zero
        post_neg <- round(mean(post_p < 0)*100, 1)
        
        # define axis plotting parameters --> only left most panel should have labels
        show_ylab <- (m == "GRO3" & p == "ibd")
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
}

dev.off()





###### CONTRAST PLOTS
# save plotting code for one contrast panel in function
plot_contrast <- function(contrast, title, label_right, label_left) {
  # calculate percentage of contrast below 0
  below0 <- round(mean(contrast < 0), 3)*100
  # calculate percentage of contrast above 0
  above0 <- 100 - below0
  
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
  mtext(label_right, side = 3, line = -1.1, adj = 0.98, cex = 0.8)
  mtext(label_left, side = 3, line = -1.1, adj = 0.02, cex = 0.8)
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

# save plotting code for one page (grooming left, proximity right) in function
plot_contrast_page <- function(cont_groom, cont_prox, page_title, label_right, label_left) {
  par(mfrow = c(1,2), mar = c(4,4.5,3,0), oma = c(0,0,2,0))
  # plot contrast of GRO3
  plot_contrast(cont_groom, "grooming", label_right, label_left)
  par(mar = c(4,1.5,3,3))
  # plot contrast of PRO3
  plot_contrast(cont_prox, "proximity", label_right, label_left)
  # add page title
  mtext(page_title, outer = TRUE, line = 0, cex = 1.3, font = 2)
}

# fetch posterior samples of the models with default priors
post_gro <- post_all[["GRO3_default"]] # posterior samples of GRO3
post_pro <- post_all[["PRO3_default"]] # posterior samples of PRO3


###### CONTRAST PLOT IBD - PED
pdf("GRO3-PRO3_ContrastIBD-PED.pdf", 
    width = 8, height = 3.5)

# Loop through the three levels of dyad sex
for (i in strat_index$code) {
  plot_contrast_page(
    post_gro$b_ibd[,i] - post_gro$b_ped[,i], # contrast of b_ibd and b_ped for GRO3
    post_pro$b_ibd[,i] - post_pro$b_ped[,i], # contrast of b_ibd and b_ped for PRO3
    page_title = strat_index$label[i], # name of the dyad sex combination
    label_right = expression("r"["IBD"] > "r"["PED"]),
    label_left = expression("r"["PED"] > "r"["IBD"])
  )
}

dev.off()





###### CONTRAST PLOT IBD BETWEEN SEXES
# create index data frame for all pairwise comparisons
index <- data.frame(lev1 = c(1,1,2),
                    lev2 = c(2,3,3),
                    lab_right = c("fem > mix","fem > mal","mix > mal"),
                    lab_left = c("mix > fem","mal > fem","mal > mix"),
                    title = c("female vs. mixed","female vs. male","mixed vs. male"))

pdf("GRO3-PRO3_ContrastIBD-Sex.pdf", 
    width = 8, height = 3.5)

# Loop through the pairwise comparisons
for (i in 1:nrow(index)) {
  
  lev1 <- index[i,"lev1"] # first dyad sex combination of the comparison
  lev2 <- index[i,"lev2"] # second dyad sex combination of the comparison
  
  plot_contrast_page(
    post_gro$b_ibd[,lev1] - post_gro$b_ibd[,lev2], # contrast of b_ibd between the two sex combinations for GRO3
    post_pro$b_ibd[,lev1] - post_pro$b_ibd[,lev2], # contrast of b_ibd between the two sex combinations for PRO3
    page_title = index[i,"title"], # title of the comparison
    label_right = index[i,"lab_right"],
    label_left = index[i,"lab_left"]
  )
}

dev.off()
