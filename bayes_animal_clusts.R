rm(list=ls())                          # Clear environment
oldpar <- par()                        # save default graphical parameters
if (!is.null(dev.list()["RStudioGD"])) # Clear plot window
  dev.off(dev.list()["RStudioGD"])   
cat("\014")                            # Clear the Console


library(raster)
library(ggplot2)
library(gridExtra)
library(RColorBrewer)
library(dplyr)
library(truncnorm)
library(parallel)
library(dbscan)


# Path to images for processing
thermal_data_path <- "C:\\Users\\Admin\\Downloads\\test_image\\test_image\\coloring"
process_image_count <- 8 # Do not go beyond like 10

# Define number of samples to generate posterior estimates
posterior_sample_count <- 600 # Use less for faster processing

thermal_to_temp <- function(image_r) {
  # Greyscale
  image_greyscale <- 0.2989 * image_r[[1]] +
    0.5870 * image_r[[2]] +
    0.1140 * image_r[[3]]
  # Approximate range of 10-30 C for imagery
  thermal_min <- 10
  thermal_max <- 30
  mapped_temp <- image_greyscale / 255 * (thermal_max - thermal_min) + thermal_min
  return(mapped_temp)
}


process_files <- list.files(
  path = thermal_data_path,
  pattern = "*.JPG", # Change if not jpgs
  full.names = TRUE
)[1:min(process_image_count, length(list.files(thermal_data_path)))]


generate_uq_viz <- function(img_data) {
  df <- img_data$df
  posterior_means <- img_data$posterior_means
  posterior_uqs <- img_data$posterior_uqs
  posterior_threshold <- img_data$posterior_threshold
  img_meta <- img_data$metadata
  
  p_cols <- colorRampPalette(brewer.pal(9, "Oranges"))(20)
  uq_cols <- colorRampPalette(brewer.pal(9, "Greys"))(10)
  
  # Input image plot
  plot_orig <- ggplot() +
    geom_raster(data = df, aes(x, y, fill = value)) +
    scale_fill_gradientn(
      colors = c("#000000", "#FF4500", "#FFFFE0"),
      labels = scales::label_number(),
      name = "Mapped\nTemp (°C)"
    ) +
    coord_equal() +
    theme_void() +
    labs(title = paste(img_meta, " Original Thermal")) +
    theme(plot.title = element_text(size = 8, hjust = 0.5))
  
  # Posterior Mean
  plot_p_mean <- ggplot() +
    geom_raster(data = posterior_means, aes(x, y, fill = p_animal)) +
    scale_fill_gradientn(
      colors = p_cols,
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      name = "Posterior\nMean p(A)"
    ) +
    coord_equal() +
    theme_void() +
    labs(title = "Mean Det. Prob") +
    theme(plot.title = element_text(size = 8, hjust = 0.5))
  
  # Standard Deviation
  plot_p_uq <- ggplot() +
    geom_raster(data = posterior_uqs, aes(x, y, fill = p_animal_sd)) +
    scale_fill_gradientn(
      colors = uq_cols,
      labels = scales::label_number(),
      name = "Det. Prob\nStd Dev"
    ) +
    coord_equal() +
    theme_void() +
    labs(title = "Uncertainty (StdDev)") +
    theme(plot.title = element_text(size = 8, hjust = 0.5))
  
  labeled_df <- posterior_threshold %>%
    group_by(x, y, id_group) %>%
    summarise(count_nonzero = sum(value > 0), .groups = "drop") %>%
    rename(object_label = id_group)
  
  # Background pixels as 0
  labeled_df$object_label[is.na(labeled_df$object_label)] <- 0
  
  # Count objects
  num_animals <- length(unique(labeled_df$object_label[labeled_df$object_label != 0]))
  
  object_cols <- colorRampPalette(brewer.pal(max(3, min(8, num_animals + 1)), "Dark2"))(num_animals + 1)
  
  # Background
  object_cols[1] <- "#404040"
  
  plot_counts <- ggplot() +
    geom_raster(data = labeled_df, aes(x, y, fill = as.factor(object_label))) +
    scale_fill_manual(
      values = object_cols,
      guide = "none"
    ) +
    coord_equal() +
    theme_void() +
    labs(title = paste("Animals in Image:", num_animals)) +
    theme(plot.title = element_text(size = 8, hjust = 0.5))
  
    arranged_viz <- grid.arrange(plot_orig, plot_p_mean, plot_p_uq, plot_counts, ncol = 2)
  
  filename_safe_meta <- gsub(" ", "_", img_meta)

  out_viz_path <- paste0("detection_viz_", filename_safe_meta, "_UQ_n", posterior_sample_count, ".png")
  ggsave(out_viz_path, arranged_viz, width = 10, height = 8)
  
  return(list(path = out_viz_path, num_animals = num_animals))
}


# --- 4. BAYESIAN & UQ WORKFLOW ---
# A simplified Bayesian GMM segmentation with uncertainty quantification
run_uq_animal_detection <- function(img_path) {
  img_meta <- basename(img_path)
  temp_r <- thermal_to_temp(stack(img_path)) #Call greyscale func
  df <- data.frame(rasterToPoints(temp_r))

  names(df)[3] <- "value"

  # Priors
  # Generally guesses at min/max of temps
  thermal_max_detectable <- 40
  thermal_min_detectable <- 0
  
  img_median_temp <- median(df$value, na.rm = TRUE)
  img_hot_temp <- quantile(df$value, 0.99, na.rm = TRUE)
  
  posterior_samples <- mclapply(1:posterior_sample_count, function(n, ...) {
    
    current_mu_B <- rtruncnorm(1, a = thermal_min_detectable, b = thermal_max_detectable,
                               mean = img_median_temp, sd = 2)
    
    # Make sure animals pop in hopefully the 99%
    current_mu_A <- rtruncnorm(1, a = current_mu_B + 1, b = thermal_max_detectable + 10,
                               mean = img_hot_temp, sd = 2)
    
    current_sigma_A <- 1 / sqrt(rgamma(1, shape = 5, scale = 1/2))
    current_sigma_B <- 1 / sqrt(rgamma(1, shape = 2, scale = 1/5))
    
    # Component probabilities (likelihoods).
    p_compA <- dtruncnorm(df$value, a = thermal_min_detectable, b = thermal_max_detectable + 10,
                          mean = current_mu_A, sd = current_sigma_A)
    p_compB <- dtruncnorm(df$value, a = thermal_min_detectable, b = thermal_max_detectable + 10,
                          mean = current_mu_B, sd = current_sigma_B)
    
    # Posterior
    p_post_p_A <- (p_compA * 0.5) / ((p_compA * 0.5) + (p_compB * 0.5))
    
    # If probabilities are tiny
    p_post_p_A[is.nan(p_post_p_A)] <- 0
    
    return(p_post_p_A)
    
  }) #, mc.cores = max(1, detectCores() - 1)) # If need more cores, not good on windows
  
  posterior_matrix <- do.call(cbind, posterior_samples)
  
  # Quantify posterior mean and uncertainty
  df$p_animal <- rowMeans(posterior_matrix)
  df$p_animal_sd <- apply(posterior_matrix, 1, sd)
  
  # Change threshold (0.6-0.9) to get signitures
  threshold_matrix <- posterior_matrix > 0.7
  df$count_p_over_threshold <- rowSums(threshold_matrix)

  posterior_means <- df %>% select(x, y, p_animal)
  posterior_uqs <- df %>% select(x, y, p_animal_sd)
  
  posterior_threshold <- posterior_matrix
  posterior_threshold[] <- as.numeric(posterior_threshold)
  colnames(posterior_threshold) <- paste0("sample_", 1:posterior_sample_count)
  posterior_threshold <- as.data.frame(posterior_threshold)
  posterior_threshold <- cbind(posterior_means, posterior_threshold)
  
  # start eps 20
  # start pts 10
  # iter 10
  hot_pixels <- df[df$p_animal > 0.7, c("x", "y")]
  
  if (nrow(hot_pixels) == 0) {
    id_groups <- data.frame(x = numeric(), y = numeric(), id_group = numeric())
  } else {
    
    current_eps <- 20 # Distance between pixel in clusters       
    current_minPts <- 12 # Min points in cluster
    max_iterations <- 10      
    iteration <- 1
    found_clusters <- FALSE
    
    while(iteration <= max_iterations && !found_clusters) {
      db_res <- dbscan(hot_pixels, eps = current_eps, minPts = current_minPts)
      
      if (max(db_res$cluster) > 0) {
        found_clusters <- TRUE
      } else {
        current_eps <- current_eps + 2 # was 5
        current_minPts <- max(2, current_minPts - 1) 
        iteration <- iteration + 1
      }
    }

    id_groups <- hot_pixels
    id_groups$id_group <- db_res$cluster
    

    if (found_clusters) {
      
      max_aspect_ratio <- 3.5 # > 3.5 hopefully stick or water not animal
      
      shape_metrics <- id_groups %>%
        filter(id_group > 0) %>%
        group_by(id_group) %>%
        summarise(
          n_pts = n(),
          var_x = ifelse(n_pts > 2, var(x), 0),
          var_y = ifelse(n_pts > 2, var(y), 0),
          cov_xy = ifelse(n_pts > 2, cov(x, y), 0),
          .groups = "drop"
        ) %>%
        mutate(
          tr_A = var_x + var_y,
          det_A = var_x * var_y - cov_xy^2,
          
          # Calculate eigenvalues
          lambda_1 = (tr_A + sqrt(pmax(0, tr_A^2 - 4 * det_A))) / 2,
          lambda_2 = (tr_A - sqrt(pmax(0, tr_A^2 - 4 * det_A))) / 2,
          
          # Calculate aspect ratio
          aspect_ratio = sqrt(lambda_1 / (lambda_2 + 1e-6))
        )
      
      # Clusters that fail test
      invalid_clusters <- shape_metrics %>%
        filter(aspect_ratio > max_aspect_ratio | n_pts < 3) %>%
        pull(id_group)
      
      # Failing clusters to 0
      id_groups <- id_groups %>%
        mutate(id_group = ifelse(id_group %in% invalid_clusters, 0, id_group))
    }
  }
  
  posterior_threshold <- left_join(posterior_threshold, id_groups, by = c("x", "y"))
  posterior_threshold$id_group[is.na(posterior_threshold$id_group)] <- 0

  posterior_threshold <- posterior_threshold %>%
    tidyr::pivot_longer(
      cols = starts_with("sample_"),
      names_to = "sample",
      names_prefix = "sample_",
      values_to = "value"
    )
  
  return(list(
    df = df,
    posterior_means = posterior_means,
    posterior_uqs = posterior_uqs,
    posterior_threshold = posterior_threshold,
    metadata = img_meta
  ))
}


final_detection_reports <- lapply(process_files, function(file) {
  message(paste("Processing image:", basename(file)))
  # A. Run Bayesian UQ Model
  img_analysis_data <- run_uq_animal_detection(file)
  # B. Generate Visualization
  viz_report <- generate_uq_viz(img_analysis_data)
  message(paste("Visualization saved:", viz_report$path))
  message(paste("Detected animals:", viz_report$num_animals))
  return(viz_report)
})