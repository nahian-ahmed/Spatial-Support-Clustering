####################
# Analysis helpers

# February 20, 2026
####################

library(aricode)
library(PRROC)
library(dplyr)
library(sf)


# summarize_clusterings <- function(all_clusterings, all_site_geometries, units = "m") {
  
#   all_summaries_list <- list()
  
#   # Set unit divisors
#   area_divisor <- 1.0
#   area_unit_label <- "m2"
  
#   if (units == "km") {
#     area_divisor <- 1000000.0
#     area_unit_label <- "km2"
#   }
  
#   for (method_name in names(all_clusterings)) {
    
#     cat(paste("--- Summarizing clustering for:", method_name, "---\n"))
    
#     # 1. Get the correct points dataframe
#     cluster_data <- all_clusterings[[method_name]]
#     if (is.list(cluster_data) && "result_df" %in% names(cluster_data)) {
#       cluster_data <- cluster_data$result_df
#     }
    
#     # 2. Get the correct geometries dataframe
#     geom_data <- all_site_geometries[[method_name]]
    
#     # Skip if either is missing (e.g., a method failed)
#     if (is.null(cluster_data) || is.null(geom_data)) {
#       cat(paste("    - WARNING: Missing cluster or geometry data for", method_name, ". Skipping.\n"))
#       next
#     }
    
#     # --- 3. Calculate Point Stats (Metrics 1-5) ---
#     # (n_points per site)
#     point_stats <- cluster_data %>%
#       group_by(site) %>%
#       dplyr::summarise(n_points = n())%>%
#       dplyr::mutate(site = as.character(site))
      
 
#     # --- 5. Calculate Area Stats (Metrics 10-13) ---
#     # (area of the site geometry)
#     # Geometries are in Albers (meters), so st_area() returns m^2
#     geom_data$area_m2 <- as.numeric(sf::st_area(geom_data))
    

#     if("site" %in% names(geom_data)) {
#         geom_data$site <- as.character(geom_data$site)
#     }
    
#     # --- 6. Join all stats by site ---
#     # We use geom_data as the base, as it represents the definitive list of sites
#     site_summary <- geom_data %>%
#       dplyr::left_join(point_stats, by = "site") 
      
#     # Handle sites that might have had 0 points (n_points=NA)
#     # site_summary$n_points[is.na(site_summary$n_points)] <- 0

      
#     # --- 7. Apply Unit Conversions ---
#     site_summary$area <- site_summary$area_m2 / area_divisor
    
#     # --- 8. Aggregate final metrics for the method ---
#     method_summary <- site_summary %>%
#       sf::st_drop_geometry() %>% # Drop geometry before summarizing
#       dplyr::summarise(
#         n_sites = n(),
#         min_points = min(n_points),
#         max_points = max(n_points),
#         mean_points = mean(n_points),
        
#         min_area = min(area),
#         max_area = max(area),
#         mean_area = mean(area)
#       )
    
#     method_summary$method <- method_name
    
#     # Add to our list
#     all_summaries_list[[method_name]] <- method_summary
#   }
  
#   # Combine all method summaries into one dataframe
#   final_df <- dplyr::bind_rows(all_summaries_list)
  
#   # Rename columns to include units
#   colnames(final_df) <- gsub("_area", paste0("_area_", area_unit_label), colnames(final_df))
  
#   # Reorder columns to be logical
#   final_df <- final_df %>%
#     dplyr::select(
#       method,
#       n_sites,
#       min_points,
#       max_points,
#       mean_points,
#       dplyr::starts_with("min_area"),
#       dplyr::starts_with("max_area"),
#       dplyr::starts_with("mean_area"),
#     )
  
#   return(final_df)
# }



summarize_clusterings <- function(
    all_clusterings,
    all_site_geometries,
    units = "m",
    all_w_matrices = NULL
) {

  all_summaries_list <- list()

  area_divisor <- 1.0
  area_unit_label <- "m2"

  if (units == "km") {
    area_divisor <- 1000000.0
    area_unit_label <- "km2"
  }

  for (method_name in names(all_clusterings)) {

    cat(paste("--- Summarizing clustering for:", method_name, "---\n"))

    # 1. Extract points dataframe
    cluster_data <- all_clusterings[[method_name]]
    if (is.list(cluster_data) && "result_df" %in% names(cluster_data)) {
      cluster_data <- cluster_data$result_df
    } else if (is.list(cluster_data) && "data" %in% names(cluster_data)) {
      cluster_data <- cluster_data$data
    }

    if (is.null(cluster_data)) {
      cat(paste("    - WARNING: Missing cluster data for", method_name, ". Skipping.\n"))
      next
    }

    # 2. Extract polygon geometry or area-weighted W matrix
    geom_data <- if (!is.null(all_site_geometries)) all_site_geometries[[method_name]] else NULL
    w_data <- if (!is.null(all_w_matrices)) all_w_matrices[[method_name]] else NULL

    if (is.null(geom_data) && is.null(w_data)) {
      cat(paste("    - WARNING: Missing geometry and W matrix for", method_name, ". Skipping.\n"))
      next
    }

    # 3. Point stats per site
    point_stats <- cluster_data %>%
      dplyr::group_by(site) %>%
      dplyr::summarise(n_points = dplyr::n(), .groups = "drop") %>%
      dplyr::mutate(site = as.character(site))

    # 4. Area stats per site (prefer polygons if present, else effective support area from W_area)
    if (!is.null(geom_data)) {
      geom_tbl <- geom_data %>%
        sf::st_drop_geometry() %>%
        dplyr::mutate(
          site = as.character(site),
          area_m2 = as.numeric(sf::st_area(geom_data))
        ) %>%
        dplyr::select(site, area_m2)
    } else {
      site_ids <- if (!is.null(rownames(w_data))) rownames(w_data) else as.character(seq_len(nrow(w_data)))
      # w_data holds area weights in km^2; convert to m^2 for consistent unit scaling
      geom_tbl <- data.frame(
        site = as.character(site_ids),
        area_m2 = as.numeric(Matrix::rowSums(w_data)) * 1000000.0,
        stringsAsFactors = FALSE
      )
    }

    # 5. Join & convert units
    site_summary <- geom_tbl %>%
      dplyr::left_join(point_stats, by = "site") %>%
      dplyr::mutate(area = area_m2 / area_divisor)

    method_summary <- site_summary %>%
      dplyr::summarise(
        n_sites = dplyr::n(),
        min_points = min(n_points, na.rm = TRUE),
        max_points = max(n_points, na.rm = TRUE),
        mean_points = mean(n_points, na.rm = TRUE),
        min_area = min(area, na.rm = TRUE),
        max_area = max(area, na.rm = TRUE),
        mean_area = mean(area, na.rm = TRUE)
      )

    method_summary$method <- method_name
    all_summaries_list[[method_name]] <- method_summary
  }

  final_df <- dplyr::bind_rows(all_summaries_list)
  if (nrow(final_df) == 0L) return(final_df)

  colnames(final_df) <- gsub("_area", paste0("_area_", area_unit_label), colnames(final_df))

  final_df <- final_df %>%
    dplyr::select(
      method,
      n_sites,
      min_points,
      max_points,
      mean_points,
      dplyr::starts_with("min_area"),
      dplyr::starts_with("max_area"),
      dplyr::starts_with("mean_area")
    )

  return(final_df)
}

calculate_clustering_stats <- function(ref_df, comp_df) {
  
  # Ensure we have the required libraries
  if (!requireNamespace("aricode", quietly = TRUE)) {
    warning("Package 'aricode' is required for AMI and NID. Returning NAs.")
    return(list(ARI = NA, AMI = NA, NID = NA))
  }
  
  # 1. Align the dataframes by checklist_id
  # We use inner_join to ensure we are comparing the exact same checklists
  # Renaming columns to avoid collision
  aligned_data <- dplyr::inner_join(
    ref_df %>% dplyr::select(checklist_id, ref_label = site),
    comp_df %>% dplyr::select(checklist_id, comp_label = site),
    by = "checklist_id"
  )
  
  if (nrow(aligned_data) == 0) {
    warning("No matching checklists found between the two clusterings.")
    return(list(ARI = NA, AMI = NA, NID = NA))
  }
  
  # 2. Calculate Metrics
  c1 <- aligned_data$ref_label
  c2 <- aligned_data$comp_label
  
  # Adjusted Rand Index
  ari_val <- aricode::ARI(c1, c2)
  
  # Adjusted Mutual Information
  ami_val <- aricode::AMI(c1, c2)
  
  # Normalized Information Distance (1 - NMI)
  # aricode::NID usually calculates 1 - NMI. 
  nid_val <- aricode::NID(c1, c2)
  
  return(list(
    ARI = ari_val,
    AMI = ami_val,
    NID = nid_val
  ))
}


compute_clustering_similarity <- function(all_clusterings, ref_methods, comp_methods) {
  
  
  
  clustering_similarity_list <- list()
  
  for (ref_name in ref_methods) {
    for (comp_name in comp_methods) {
      
      # Extract Reference Dataframe
      ref_dat <- all_clusterings[[ref_name]]
      if (is.list(ref_dat) && "result_df" %in% names(ref_dat)) ref_dat <- ref_dat$result_df
      
      # Extract Comparison Dataframe
      comp_dat <- all_clusterings[[comp_name]]
      if (is.list(comp_dat) && "result_df" %in% names(comp_dat)) comp_dat <- comp_dat$result_df
      
      # Skip if missing
      if (is.null(ref_dat) || is.null(comp_dat)) next
      
      # Calculate Stats (uses existing function in analysis_helpers.R)
      stats <- calculate_clustering_stats(ref_dat, comp_dat)
      
      # Store
      clustering_similarity_list[[length(clustering_similarity_list) + 1]] <- data.frame(
        reference_method = ref_name,
        comparison_method = comp_name,
        ARI = stats$ARI,
        AMI = stats$AMI,
        NID = stats$NID
      )
    }
  }
  
  # Combine into single dataframe
  final_df <- dplyr::bind_rows(clustering_similarity_list)
  return(final_df)
}



#' Calculate Descriptive Statistics for Simulated Datasets
#'
#' This function takes simulated training and test dataframes and calculates
#' key descriptive statistics for both, returning them as a single-row dataframe.
summarize_datasets <- function(train_data, test_data) {
  
  # --- 1. Calculate Training Statistics ---
  
  # Get unique site-level data from the training set.
  # 'occupied' (Z_i) and 'N' (N_i) are constant for all
  # checklists at a given site.
  train_sites <- dplyr::distinct(train_data, site, .keep_all = TRUE)
  
  # 1. Mean site-level abundance (N_i)
  train_site_mean_abundance <- mean(train_sites$N, na.rm = TRUE)
  
  # 2. Site-level occupancy rate (Z_i)
  train_site_occupancy_rate <- mean(train_sites$occupied, na.rm = TRUE)
  
  # 3. Point-level detection rate (d_it)
  train_point_detection_rate <- mean(train_data$detection, na.rm = TRUE)
  
  # 4. Point-level prevalence (y_it)
  train_point_prevalence <- mean(train_data$species_observed, na.rm = TRUE)
  
  
  # --- 2. Calculate Test Statistics ---
  # For test data, each point is effectively its own "site".
  
  # 5. Mean point-level abundance (N_j)
  test_site_mean_abundance <- mean(test_data$N, na.rm = TRUE)
  
  # 6. Point-level occupancy rate (Z_j)
  test_site_occupancy_rate <- mean(test_data$occupied, na.rm = TRUE)
  
  # 7. Point-level detection rate (d_j)
  test_point_detection_rate <- mean(test_data$detection, na.rm = TRUE)
  
  # 8. Point-level prevalence (y_j)
  test_point_prevalence <- mean(test_data$species_observed, na.rm = TRUE)
  
  
  # --- 3. Combine and Return ---
  
  # Return as a single-row data.frame
  stats_row <- data.frame(
    train_site_mean_abundance = train_site_mean_abundance,
    train_site_occupancy_rate = train_site_occupancy_rate,
    train_point_detection_rate = train_point_detection_rate,
    train_point_prevalence = train_point_prevalence,
    test_site_mean_abundance = test_site_mean_abundance,
    test_site_occupancy_rate = test_site_occupancy_rate,
    test_point_detection_rate = test_point_detection_rate,
    test_point_prevalence = test_point_prevalence
  )
  
  return(stats_row)
}




#' Calculate Classification Metrics (AUC/AUPRC)
calculate_classification_metrics <- function(pred_prob, true_labels) {
  
  # 1. Basic length validation
  if (length(pred_prob) != length(true_labels)) {
    warning("Length of predictions and truth do not match")
    return(list(auc = NA, auprc = NA))
  }
  
  # 2. Handle NAs
  valid_idx <- !is.na(pred_prob) & !is.na(true_labels)
  pred_prob <- pred_prob[valid_idx]
  true_labels <- true_labels[valid_idx]

  # 3. Handle edge case
  if (length(unique(true_labels)) < 2) {
    return(list(auc = NA, auprc = NA))
  }

  
  # 4. Calculate AUPRC (Precision-Recall)
  pr_obj <- try({
    PRROC::pr.curve(
      scores.class0 = pred_prob[true_labels == 1], 
      scores.class1 = pred_prob[true_labels == 0], 
      curve = FALSE
    )
  }, silent = TRUE)
  
  # 5. Calculate AUC (ROC)
  roc_obj <- try({
    PRROC::roc.curve(
      scores.class0 = pred_prob[true_labels == 1], 
      scores.class1 = pred_prob[true_labels == 0], 
      curve = FALSE
    )
  }, silent = TRUE)
  
  # 6. Extract values safely
  auprc_val <- NA
  if (!inherits(pr_obj, "try-error") && !is.null(pr_obj$auc.integral)) {
    auprc_val <- pr_obj$auc.integral
  }

  auc_val <- NA
  if (!inherits(roc_obj, "try-error") && !is.null(roc_obj$auc)) {
    auc_val <- roc_obj$auc
  }
  
  return(list(
    auc = auc_val,
    auprc = auprc_val
  ))
}