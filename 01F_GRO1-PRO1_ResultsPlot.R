######################################
### GRO1 AND PRO1 RESULTS PLOTTING ###
######################################

# NOTE: Plots were created separately and merged using Inkcape

# R version 4.5.0

# load required libraries
library(rethinking) # v2.44
library(scico) # v1.5.0
library(data.table) # v1.18.2.1

set.seed(1) # make the jitter and random offsets of the outliers reproducible



###### PREDICTION GRID (SHARED BY GRO1 AND PRO1)
# plot the possible range of rIBD within each rPED value
# show predictions for all theoretically possible combinations of r_IBD and r_PED
# load empirically measured rIBD range
all <- read.csv("IBD_PED_ALL.csv", header = T, sep = ",")

# work with LKs pedigree to determine extract only relationships we can be certain about
ped <- read.table("Pedigree_ALL_3Generations.txt",
                  header = T, sep = "\t")
str(ped) # nrow = 385003

# exclude dyads for which r is not certain, due to gaps in parental or grandparental generation
# r is only certain if known_tot == 12 (the number of known ancestors within 3 generations is complete)
ped_clear <- subset(ped, ped$known_tot == 12) # nrow = 192955

# filter all for certain dyads
all <- merge(all, ped_clear[,c("dyad_sorted","known_tot")], all.x = F, all.y = F, by = "dyad_sorted")

# Scale ibd and ped in all
all$ibd_sqrt <- sqrt(all$prop_genome_shared_8cm)
all$ped_sqrt <- sqrt(all$r_3gen)

# extract unique ped values
ped_vals <- sort(unique(all$ped_sqrt))
# create a grid of ibd values per ped value to use for predictions
grid <- do.call(rbind, lapply(ped_vals, function(ped) {
  # extract all ibd values per ped value
  ibd_subset <- as.vector(all[abs(all$ped_sqrt - ped) < 0.01, "ibd_sqrt"])
  # create an even grid within range of ibd
  ibd_seq <- seq(min(ibd_subset, na.rm = T), 
                 max(ibd_subset, na.rm = T), 
                 length.out = 500)
  # save as data frame for predictions
  data.frame(
    ped_sqrt = ped,
    ibd_sqrt = ibd_seq,
    hrs_both_pres = 1
  )
}))

# compute coordinates of x and y axes
# this step is necessary as we want the real ped and IBD values on the axes labels
# however, the plot is still based on z-transformed values
x_lab <- seq(0, 0.6, by = 0.1) # axis labels of r_PED
y_lab <- seq(0, 0.6, by = 0.1) # axis labels of r_IBD



###### FUNCTIONS
# save loading of the data underlying a model in function
load_model_data <- function(file) {
  e <- new.env() # create a separate environment so the global one stays clean
  load(file, envir = e) # load the .RDATA file into the separate environment
  e$data # return the data frame stored in the file
}

# save predictions in function
predict_ibd_ped <- function(post, grid) {
  # draw samples, sum predictors, then take mean
  # predict response variable for values in grid (rows = grid values, columns = posterior samples)
  lambda_samples <- exp(
    outer(grid$ibd_sqrt, post$b_ibd) + # effect of r_IBD
      outer(grid$ped_sqrt, post$b_ped) + # effect of r_PED
      rep(post$a, each = nrow(grid)) + # intercept of each posterior sample
      log(grid$hrs_both_pres) # offset: observation effort
  )
  # take mean of all predictions
  grid$lambda_hat <- rowMeans(lambda_samples)
  
  # group the data by unique combinations of ibd_z and ped_z and compute mean lambda_hat for each combination
  agg_pred <- aggregate(lambda_hat ~ ibd_sqrt + ped_sqrt, data = grid, FUN = mean)
  # take the aggregated predictions and reshape them into a matrix
  zmat_pred <- with(agg_pred, tapply(lambda_hat, list(ped_sqrt, ibd_sqrt), mean))
  
  # remove last ped_z row as we have no empirical data for this ped value
  zmat_pred <- zmat_pred[-nrow(zmat_pred), , drop = FALSE]
  
  list(agg_pred = agg_pred, zmat_pred = zmat_pred) # return both objects
}

# save plotting code in function
plot_ibd_ped <- function(file, title, pred, grid, viol) {
  
  agg_pred <- pred$agg_pred # aggregated predictions
  zmat_pred <- pred$zmat_pred # predictions as matrix (rows = r_PED, columns = r_IBD)
  
  # set up color palette
  col.key <- data.table(color = colorRampPalette(rev(scico(10, palette ="bamako")[2:9]))(100),
                        value = seq(from = min(agg_pred$lambda_hat), to = max(agg_pred$lambda_hat), along.with = 1:100))
  
  # plot it!
  pdf(file, 
      width = 6, height = 6)
  par(mar = c(4,4,2,2), mfrow = c(1,1))
  
  # Set up empty plot
  plot(1, type = "n", 
       xlim = range(x_lab), 
       ylim = range(y_lab),
       xlab = "", ylab = "", xaxt = "n", yaxt = "n", bty = "n")
  
  # Get unique ped_z and ibd_z values
  ped_vals <- as.numeric(rownames(zmat_pred))
  ibd_vals <- as.numeric(colnames(zmat_pred))
  
  # Draw rectangles with fixed width, clipped to actual range
  for (i in seq_along(ped_vals)) {
    current_ped <- ped_vals[i]
    # Use a small tolerance to find matching rows in the grid
    matching_rows <- grid$ibd_sqrt[abs(grid$ped_sqrt - current_ped) < 1e-7]
    # Check if we actually found data for this ped_val
    if (length(matching_rows) == 0) {
      warning(paste("No grid data found for ped_sqrt =", current_ped))
      next
    }
    allowed_ibd_range <- range(matching_rows, na.rm = TRUE)^2
    y_min_limit <- allowed_ibd_range[1]
    y_max_limit <- allowed_ibd_range[2]
    for (j in seq_along(ibd_vals)) {
      val <- zmat_pred[i, j]
      if(is.na(val)) next 
      col_idx <- findInterval(val, col.key$value)
      col_idx <- max(1, min(col_idx, nrow(col.key)))
      x_center <- current_ped^2
      y_center <- ibd_vals[j]^2
      # Calculate the theoretical rect boundaries
      y_low  <- y_center - 0.02
      y_high <- y_center + 0.02
      # CLIPPING
      y_low_clipped  <- max(y_low, y_min_limit)
      y_high_clipped <- min(y_high, y_max_limit)
      if (y_high_clipped > y_low_clipped) {
        rect(xleft   = x_center - 0.02,
             xright  = x_center + 0.02,
             ybottom = y_low_clipped,
             ytop    = y_high_clipped,
             col     = col.key$color[col_idx],
             border  = NA)
      }
    }
  }
  box()
  
  # plot sample on which inference relies as violins
  for (i in as.vector(unique(viol$ped))) {
    viol2 <- unique(subset(viol[,c("dyad_sorted","ibd","ped")], ped == i))
    ibd_dat <- viol2$ibd # r_IBD values of all dyads with this r_PED value
    if(length(unique(ibd_dat)) > 1 & quantile(ibd_dat, 0.25, na.rm = TRUE) != quantile(ibd_dat, 0.75, na.rm = TRUE)) {
      # Define whisker limits (like boxplot: Q1 - 1.5*IQR, Q3 + 1.5*IQR)
      q1 <- quantile(ibd_dat, 0.25, na.rm = TRUE)
      q3 <- quantile(ibd_dat, 0.75, na.rm = TRUE)
      iqr <- q3 - q1
      lower <- max(min(ibd_dat), q1 - 1.5 * iqr)
      upper <- min(max(ibd_dat), q3 + 1.5 * iqr)
      
      # Density only within whiskers
      d <- density(ibd_dat)
      keep <- d$x >= lower & d$x <= upper
      d$x <- d$x[keep]
      d$y <- d$y[keep]
      
      # Scale density width (back to constant)
      d$y <- d$y / max(d$y) * 0.02
      
      x_pos <- i
      
      # Draw violin (trimmed to whisker range) with transparency
      polygon(c(x_pos - d$y, rev(x_pos + d$y)),
              c(d$x, rev(d$x)),
              col = "transparent",
              border = "white")
      
      # Median line
      med <- median(ibd_dat, na.rm = TRUE)
      y_med <- d$y[which.min(abs(d$x - med))]
      lines(c(x_pos - y_med + 0.007, x_pos + y_med - 0.007),
            c(med, med),
            col = "white", lwd = 2)
      
      # Plot outliers as points
      outliers <- ibd_dat[ibd_dat < lower | ibd_dat > upper]
      if (length(outliers) > 0) {
        x_jitter <- x_pos + runif(length(outliers), -0.005, 0.005)
        points(x_jitter, outliers,
               pch = 16, col = adjustcolor("white", alpha.f = 0.3), cex = 0.5)
      }
    } else {
      points(ibd ~ jitter(ped), data = subset(viol2, abs(ped - i) < 0.01),
             col = adjustcolor("white", alpha = 0.3), cex = 0.3, pch = 16)
    }
  }
  
  axis(side = 2, at = y_lab, labels = y_lab, cex = 1, las = 1, lwd = 0, lwd.ticks = 1)
  axis(side = 1, at = x_lab, labels = x_lab, cex = 1, lwd = 0, lwd.ticks = 1)
  mtext(side = 1, text = expression("r"["PED"]), line = 2.5, cex = 1.2)
  mtext(side = 2, text = expression("r"["IBD"]), line = 2.5, cex = 1.2)
  mtext(side = 3, text = title, line = 0.5, cex = 1.5)
  
  # Set up empty plot and plot the legend only --> merge in INKSCAPE
  par(fig = c(0,.85,0,1), mar = c(4,4,2,0))
  plot(1, type = "n", 
       xlim = c(-0.2252019, 11), 
       ylim = c(-1.2, 10),
       xlab = "", ylab = "", xaxt = "n", yaxt = "n")
  par(fig = c(.87, 0.97, .4, .6), mar = c(0.1,0.1,0.5,2.5), new = TRUE)
  plot(x = rep(1,length(col.key$value)), y = col.key$value, xlim = c(0,1), col = col.key$color, 
       type = "n", xaxs = "i", yaxs = "i", ann = F, axes = F)
  segments(x0 = 0, x1 = 1, y0 = col.key$value, y1 = col.key$value, col = col.key$color, lwd = 5)
  axis(side = 4,lwd = 0, las = 2, line = -.75)
  
  dev.off()
}



###### GROOMING AND PROXIMITY
# define the settings of each model
models <- list(
  GRO1 = list(data_file = "GroomDir_AllCertain.RDATA", # data underlying the model
              pdf_file = "Groom_IBD-PED.pdf", # name of the plot
              title = "predicted grooming counts/hour"), # title of the plot
  PRO1 = list(data_file = "Proximity_AllCertain.RDATA", # data underlying the model
              pdf_file = "Proximity_IBD-PED.pdf", # name of the plot
              title = "predicted proximity counts/hour") # title of the plot
)

# loop through models
for (m in names(models)) {
  
  # load model results
  fit <- readRDS(file.path("output", paste0(m, "_default.rds"))) # read the fitted model with the default priors
  
  # extract posterior samples from model
  post <- extract.samples(fit)
  rm(fit) # remove the fitted model to free memory
  
  # predict response variable for the grid
  pred <- predict_ibd_ped(post, grid)
  
  # create data set to plot violins (depict the data used for modelling)
  viol <- load_model_data(models[[m]]$data_file)
  
  # plot it!
  plot_ibd_ped(models[[m]]$pdf_file, models[[m]]$title, pred, grid, viol)
}
