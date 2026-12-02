#########################################################
### PRIOR SENSITIVITY AND CONTRASTS FOR GRO2 AND PRO2 ###
#########################################################

# NOTE: Editing of labels etc. was done in Inkscape

# R version 4.5.0

# load required library
library(rethinking) # v2.44

# load data of GRO3 models
load("GRO2.RDATA")
gro_0_0.5 <- extract.samples(groom_ulam)
load("GRO2_PRIOR0-5.RDATA")
gro_0_5 <- extract.samples(groom_ulam)
load("GRO2_PRIOR1-1.RDATA")
gro_1_1 <- extract.samples(groom_ulam)
load("GRO2_PRIOR-1-1.RDATA")
gro_neg1_1 <- extract.samples(groom_ulam)

# load data of PRO3 models
load("PRO2.RDATA")
pro_0_0.5 <- extract.samples(prox_ulam)
load("PRO2_PRIOR0-5.RDATA")
pro_0_5 <- extract.samples(prox_ulam)
load("PRO2_PRIOR1-1.RDATA")
pro_1_1 <- extract.samples(prox_ulam)
load("PRO2_PRIOR-1-1.RDATA")
pro_neg1_1 <- extract.samples(prox_ulam)



priors <- data.frame(mean = c(0,0,0,0,1,1,-1,-1),
                     variance = c(0.5,0.5,5,5,1,1,1,1),
                     ymax = c(1,1,0.2,0.2,0.6,0.6,0.6,0.6))
rownames(priors) <- c("gro_0_0.5","prox_0_0.5","gro_0_5","prox_0_5","gro_1_1","prox_1_1","gro_neg1_1","prox_neg1_1")



###### SENSITIVITY PLOT
# save the prior specifications used
priors <- data.frame(mean = c(0,0,0,0,1,1,-1,-1),
                     variance = c(0.5,0.5,5,5,1,1,1,1),
                     ymax = c(1.2,1.2,0.6,0.6,0.8,0.8,0.8,0.8))
rownames(priors) <- c("gro_0_0.5","prox_0_0.5","gro_0_5","prox_0_5","gro_1_1","prox_1_1","gro_neg1_1","prox_neg1_1")
# create index of kinline-stratifications
strat_index <- data.frame(code = c(1,2,3),
                          label = c("maternal","multiple","paternal"))

params <- list(
  list(
    prior = prior,
    index = "ibd",
    post = post$b_ibd[,i],
    label = paste0("b_ibd: normal(", priors[j, "mean"], ", ", priors[j, "variance"], ")"),
    post_neg = round(((length(subset(post$b_ibd[, i], post$b_ibd[, i] < 0))/length(post$b_ibd[, i]))*100), 1)
  ),
  list(
    prior = prior,
    post = post$b_ped[,i],
    index = "ped",
    label = paste0("b_ped: normal(", priors[j, "mean"], ", ", priors[j, "variance"], ")"),
    post_neg = round(((length(subset(post$b_ped[, i], post$b_ped[, i] < 0))/length(post$b_ped[, i]))*100), 1)
  )
)
pdf("GRO2-PRO2_PriorSensitivity.pdf", 
    width = 8, height = 10) 
# loop through each stratification
for(i in strat_index$code){
  par(mfrow = c(4, 4), mar = c(4, 0.5, 3, 0.5), oma = c(0, 4, 0, 0))
  
  # loop through different prior specifications
  for(j in c("gro_0_0.5","prox_0_0.5","gro_0_5","prox_0_5","gro_1_1","prox_1_1","gro_neg1_1","prox_neg1_1")){
    
    # fetch element
    post <- get(j)
    
    # define prior
    prior <- rnorm(100, priors[j, "mean"], priors[j, "variance"])
    
    # save necessary plotting parameters
    params <- list(
      list(
        index = "ibd", # define index
        prior = prior, # prior distribution
        post = post$b_ibd[,i], # posterior distribution or b_ibd
        label = paste0("b_ibd: normal(", priors[j, "mean"], ", ", priors[j, "variance"], ")"), # label
        post_neg = round(((length(subset(post$b_ibd[, i], post$b_ibd[, i] < 0))/length(post$b_ibd[, i]))*100), 1) # calculate the fraction of posterior draws below zero
      ),
      list(
        index = "ped", # define index
        prior = prior, # prior distribution
        post = post$b_ped[,i], # posterior distribution or b_ped
        label = paste0("b_ped: normal(", priors[j, "mean"], ", ", priors[j, "variance"], ")"), # label
        post_neg = round(((length(subset(post$b_ped[, i], post$b_ped[, i] < 0))/length(post$b_ped[, i]))*100), 1) # calculate the fraction of posterior draws below zero
      )
    )
    
    # loop through params
    for (p in params) {
      # define axis plotting parameters --> only left most panel should have labels
      if(strsplit(j, "_")[[1]][1] == "gro" & p$index == "ibd"){
        col_axis = "black"
        show_ylab = TRUE
      } else {
        col_axis = "transparent"
        show_ylab = FALSE
      }
      # sample prior distribution
      d_prior <- density(p$prior)
      # sample posterior distribution
      d_post  <- density(p$post)
      # define limits for x-axis
      x_lim <- max(abs(range(d_prior$x, d_post$x)))
      
      # create empty plot panel
      plot(
        d_prior,
        main = p$label,
        ylab = "",
        xlab = "",
        las = 1,
        yaxt = "n", xaxt = "n", bty = "n",
        ylim = range(0, d_prior$y, d_post$y),
        xlim = c(-x_lim, x_lim),
        type = "n",
      )
      # add information on % of posterior draws below zero
      legend("topright", legend = paste0(p$post_neg,"%"), bty = "n")
      # add axis labels
      if(show_ylab) {
        axis(2, col.axis = col_axis, las = 1, cex.axis = 1.3, lwd = 0, lwd.ticks = 1)
      } else {
        axis(2, labels = FALSE, col.axis = col_axis, lwd = 0, lwd.ticks = 1)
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
      curve(dnorm(x, priors[j, "mean"], priors[j, "variance"]),
            lwd = 3, col = "#C5AE3C", add = TRUE)
      # add median of prior distribution
      abline(v = priors[j, "mean"], col = "#C5AE3C", lty = 2)
      # add posterior distribution
      lines(d_post, lwd = 3, col = "#2B562C")
      # add median of posterior distribution
      abline(v = median(p$post),  col = "#2B562C",  lty = 2)
      # add 89% credible interval
      ci_89 <- PI(p$post, prob = 0.89)
      lines(x = ci_89, y = c(0, 0), col = "#2B562C", lwd = 4)
      # add median of 89% credible interval
      points(x = median(p$post), y = 0, col = "#2B562C", pch = 19, cex = 1.5)
      # draw box
      box()
    }
  }
}

dev.off()





###### CONTRAST PLOT IBD - PED
kinline <- c("maternal","multiple", "paternal")

pdf("GRO2-PRO2_ContrastIBD-PED.pdf", 
    width = 8, height = 3.5)

# Loop through the three levels of kinline
for (i in 1:3) {
  # compute contrast of b_ibd and b_ped for GRO1
  rel_cont_groom <- gro_0_0.5$b_ibd[,i] - gro_0_0.5$b_ped[,i]
  # calculate percentage of contrast below 0
  below0_groom <- round(nrow(subset(rel_cont_groom, rel_cont_groom < 0))/nrow(rel_cont_groom), 3)*100
  # calculate percentage of contrast above 0
  above0_groom <- 100-round(nrow(subset(rel_cont_groom, rel_cont_groom < 0))/nrow(rel_cont_groom), 3)*100
  
  # compute contrast of b_ibd and b_ped for PRO1
  rel_cont_prox <- pro_0_0.5$b_ibd[,i] - pro_0_0.5$b_ped[,i]
  # calculate percentage of contrast below 0
  below0_prox <- round(nrow(subset(rel_cont_prox, rel_cont_prox < 0))/nrow(rel_cont_prox), 3)*100
  # calculate percentage of contrast above 0
  above0_prox <- 100-round(nrow(subset(rel_cont_prox, rel_cont_prox < 0))/nrow(rel_cont_prox), 3)*100
  
  par(mfrow = c(1,2), mar = c(4,4.5,3,0), oma = c(0,0,2,0))
  # set up empty plot
  plot(rel_cont_groom, ylab = "", xlab = "", las = 1, yaxt = "n", xaxt = "n", bty = "n",
       ylim = c(0,0.8), xlim = c(-3,3), type = "n", cex.axis = 1, main = "grooming")
  # add median line of contrast distribution
  abline(v = median(rel_cont_groom), col = "#2B562C", lty = 2)
  # add white rectangles to make percentages visible
  rect(xleft = -0.3, ybottom = -0.012, xright = 0.3, ytop = 0.125, col = "white", border = NA)
  # add zero-line
  abline(v = 0, col = "grey35", lty = 3)
  # add contrast distribution
  dens(rel_cont_groom,lwd=3,col="#2B562C",add = T)
  # add labels for reference
  mtext(expression("r"["IBD"] > "r"["PED"]), side = 3, line = -1.1, adj = 0.98, cex = 0.8)
  mtext(expression("r"["PED"] > "r"["IBD"]), side = 3, line = -1.1, adj = 0.02, cex = 0.8)
  # add percentage below zero
  text(x = -0.2, y = 0, labels = paste0(below0_groom, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add percentage above 0
  text(x = 0.2, y = 0, labels = paste0(above0_groom, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add axis labels
  axis(1, lwd = 0, lwd.ticks = 1)
  axis(2, las = 1, lwd = 0, lwd.ticks = 1)
  mtext(1, text = "contrast", line = 2.3, cex = 1.2)
  mtext(2, text = "density", line = 3.2, cex = 1.2)
  # draw box
  box()
  
  par(mar = c(4,1.5,3,3))
  # set up empty plot
  plot(rel_cont_prox, ylab = "", xlab = "", las = 1, yaxt = "n", xaxt = "n", bty = "n",
       ylim = c(0,0.8), xlim = c(-3,3), type = "n", cex.axis = 1, main = "proximity")
  # add median line of contrast distribution
  abline(v = median(rel_cont_prox), col = "#2B562C", lty = 2)
  # add white rectangles to make percentages visible
  rect(xleft = -0.3, ybottom = -0.012, xright = 0.3, ytop = 0.125, col = "white", border = NA)
  # add zero-line
  abline(v = 0, col = "grey35", lty = 3)
  # add contrast distribution
  dens(rel_cont_prox,lwd=3,col="#2B562C",add = T)
  # add labels for reference
  mtext(expression("r"["IBD"] > "r"["PED"]), side = 3, line = -1.1, adj = 0.98, cex = 0.8)
  mtext(expression("r"["PED"] > "r"["IBD"]), side = 3, line = -1.1, adj = 0.02, cex = 0.8)
  # add percentage below zero
  text(x = -0.2, y = 0, labels = paste0(below0_prox, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add percentage above 0
  text(x = 0.2, y = 0, labels = paste0(above0_prox, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add axis labels
  axis(1, lwd = 0, lwd.ticks = 1)
  axis(2, las = 1, lwd = 0, lwd.ticks = 1)
  mtext(1, text = "contrast", line = 2.3, cex = 1.2)
  mtext(2, text = "density", line = 3.2, cex = 1.2)
  # draw box
  box()
  
  # Add Page Title for kinline level
  mtext(paste(kinline[i]), outer = TRUE, line = 0, cex = 1.3, font = 2)
}

dev.off()





###### CONTRAST PLOT IBD BETWEEN KINLINES
# create index data frame for all pairwise comparisons
index <- data.frame(lev1 = c(1,1,2),
                    lev2 = c(2,3,3),
                    lab_right = c("mat > full","mat > pat","full > pat"),
                    lab_left = c("full > mat","pat > mat","pat > full"),
                    title = c("maternal vs. full siblings","maternal vs. paternal","full siblings vs. paternal"))

pdf("GRO2-PRO2_ContrastIBD-Kinlines.pdf", 
    width = 8, height = 3.5)

# Loop through the three levels of kinline
for (i in 1:3) {
  
  lev1 <- index[i,"lev1"]
  lev2 <- index[i,"lev2"]
  
  # compute contrast of b_ibd and b_ped for GRO1
  rel_cont_groom <- gro_0_0.5$b_ibd[,lev1] - gro_0_0.5$b_ped[,lev2]
  # calculate percentage of contrast below 0
  below0_groom <- round(nrow(subset(rel_cont_groom, rel_cont_groom < 0))/nrow(rel_cont_groom), 3)*100
  # calculate percentage of contrast above 0
  above0_groom <- 100-round(nrow(subset(rel_cont_groom, rel_cont_groom < 0))/nrow(rel_cont_groom), 3)*100
  
  # compute contrast of b_ibd and b_ped for PRO1
  rel_cont_prox <- pro_0_0.5$b_ibd[,lev1] - pro_0_0.5$b_ped[,lev2]
  # calculate percentage of contrast below 0
  below0_prox <- round(nrow(subset(rel_cont_prox, rel_cont_prox < 0))/nrow(rel_cont_prox), 3)*100
  # calculate percentage of contrast above 0
  above0_prox <- 100-round(nrow(subset(rel_cont_prox, rel_cont_prox < 0))/nrow(rel_cont_prox), 3)*100
  
  par(mfrow = c(1,2), mar = c(4,4.5,3,0), oma = c(0,0,2,0))
  # set up empty plot
  plot(rel_cont_groom, ylab = "", xlab = "", las = 1, yaxt = "n", xaxt = "n", bty = "n",
       ylim = c(0,0.8), xlim = c(-3,3), type = "n", cex.axis = 1, main = "grooming")
  # add median line of contrast distribution
  abline(v = median(rel_cont_groom), col = "#2B562C", lty = 2)
  # add white rectangles to make percentages visible
  rect(xleft = -0.3, ybottom = -0.012, xright = 0.3, ytop = 0.125, col = "white", border = NA)
  # add zero-line
  abline(v = 0, col = "grey35", lty = 3)
  # add contrast distribution
  dens(rel_cont_groom,lwd=3,col="#2B562C",add = T)
  # add labels for reference
  mtext(expression("r"["IBD"] > "r"["PED"]), side = 3, line = -1.1, adj = 0.98, cex = 0.8)
  mtext(expression("r"["PED"] > "r"["IBD"]), side = 3, line = -1.1, adj = 0.02, cex = 0.8)
  # add percentage below zero
  text(x = -0.2, y = 0, labels = paste0(below0_groom, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add percentage above 0
  text(x = 0.2, y = 0, labels = paste0(above0_groom, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add axis labels
  axis(1, lwd = 0, lwd.ticks = 1)
  axis(2, las = 1, lwd = 0, lwd.ticks = 1)
  mtext(1, text = "contrast", line = 2.3, cex = 1.2)
  mtext(2, text = "density", line = 3.2, cex = 1.2)
  # draw box
  box()
  
  par(mar = c(4,1.5,3,3))
  # set up empty plot
  plot(rel_cont_prox, ylab = "", xlab = "", las = 1, yaxt = "n", xaxt = "n", bty = "n",
       ylim = c(0,0.8), xlim = c(-3,3), type = "n", cex.axis = 1, main = "proximity")
  # add median line of contrast distribution
  abline(v = median(rel_cont_prox), col = "#2B562C", lty = 2)
  # add white rectangles to make percentages visible
  rect(xleft = -0.3, ybottom = -0.012, xright = 0.3, ytop = 0.125, col = "white", border = NA)
  # add zero-line
  abline(v = 0, col = "grey35", lty = 3)
  # add contrast distribution
  dens(rel_cont_prox,lwd=3,col="#2B562C",add = T)
  # add labels for reference
  mtext(expression("r"["IBD"] > "r"["PED"]), side = 3, line = -1.1, adj = 0.98, cex = 0.8)
  mtext(expression("r"["PED"] > "r"["IBD"]), side = 3, line = -1.1, adj = 0.02, cex = 0.8)
  # add percentage below zero
  text(x = -0.2, y = 0, labels = paste0(below0_prox, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add percentage above 0
  text(x = 0.2, y = 0, labels = paste0(above0_prox, "%"), 
       adj = 0, col = "#2B562C", cex = 1, srt = 90)
  # add axis labels
  axis(1, lwd = 0, lwd.ticks = 1)
  axis(2, las = 1, lwd = 0, lwd.ticks = 1)
  mtext(1, text = "contrast", line = 2.3, cex = 1.2)
  mtext(2, text = "density", line = 3.2, cex = 1.2)
  # draw box
  box()
  
  # add page title for kinline comparison
  mtext(paste0(index[i,"title"]), outer = TRUE, line = 0, cex = 1.3, font = 2)
}

dev.off()
