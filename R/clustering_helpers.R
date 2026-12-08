####################
# Clustering helpers
####################

# 1. SOURCE MODULAR CLUSTERING LOGIC
source("R/clustering/kmsq.R")
source("R/clustering/dbsc.R")
source("R/clustering/clustgeo.R")
source("R/clustering/voronoi_tessellations.R")
source("R/clustering/region_growing.R")
source("R/clustering/graph_diffusion.R")
source("R/clustering/agglomerative_merge.R")
source("R/clustering/bayesopt.R")

# Load required libraries
library(auk)
library(dplyr)


# Unified spatial-support BO methods  
SUPPORT_METHODS <- c("voronoiTessellations", "regionGrowing", "graphDiffusion")

is_support_method <- function(method_name) {
  method_name %in% SUPPORT_METHODS
}


#' Build atomic spatial support for one of the unified support methods
build_atomic_support <- function(
    method_name,
    checklists_df,
    cov_raster,
    state_covs,
    R_max = 500,
    B = R_max,
    gamma = 1.0,
    eta = 1.0,
    H = NULL,
    connectivity = 8L,
    return_geoms = FALSE
) {
  # Inside build_atomic_support()
  if (method_name == "voronoiTessellations") {
    return(voronoi_tessellations_atomic_support(
      checklists_df = checklists_df,
      cov_raster = cov_raster,
      R_max = R_max,
      state_covs = state_covs
    ))
  } else if (method_name == "regionGrowing") {
    return(region_growing_atomic_support(
      checklists_df = checklists_df,
      cov_raster = cov_raster,
      R_max = R_max,
      B = B,
      gamma = gamma,
      state_covs = state_covs,
      connectivity = connectivity,
      return_geoms = return_geoms
    ))
  } else if (method_name == "graphDiffusion") {
    return(graph_diffusion_atomic_support(
      checklists_df = checklists_df,
      cov_raster = cov_raster,
      R_max = R_max,
      eta = eta,
      H = H,
      state_covs = state_covs,
      connectivity = connectivity
    ))
  }
  stop(paste("Unknown unified spatial support method:", method_name))
}


#' Precompute atomic supports and full merge trees once for shared checklist geometry
build_support_merge_cache <- function(
    method_names,
    checklists_df,
    cov_raster,
    state_covs,
    rho = 0.5,
    R_max = 500,
    B = R_max,
    gamma = 1.0,
    eta = 1.0,
    H = NULL,
    connectivity = 8L,
    verify = TRUE
) {
  target_methods <- intersect(method_names, SUPPORT_METHODS)
  cache <- list()

  for (m_name in target_methods) {
    cat(sprintf("--- Precomputing atomic support & merge tree for: %s (R_max=%.0fm, rho=%.2f) ---\n",
                m_name, R_max, rho))

    atomic_res <- build_atomic_support(
      method_name = m_name,
      checklists_df = checklists_df,
      cov_raster = cov_raster,
      state_covs = state_covs,
      R_max = R_max,
      B = B,
      gamma = gamma,
      eta = eta,
      H = H,
      connectivity = connectivity,
      return_geoms = FALSE
    )

    if (isTRUE(verify)) {
      chk <- verify_support_constraints(atomic_res, cov_raster, R_max = R_max)
      if (!isTRUE(chk$all_pass)) {
        warning(sprintf(
          "[%s] Atomic constraint check failed: ME=%s, PI=%s, BR=%s (excess=%.2fm), Contig=%s (%d disc).",
          m_name, chk$mutually_exclusive, chk$point_inclusion,
          chk$bounded_reach, chk$max_reach_excess_m,
          chk$contiguity, chk$n_disconnected_clusters
        ))
      } else {
        cat(sprintf("    [Check] Atomic constraints PASS (N0=%d, max col sum=%.6f).\n",
                    nrow(atomic_res$W), chk$max_col_sum))
      }
    }

    tree <- build_merge_tree(
      atomic_res = atomic_res,
      cov_raster = cov_raster,
      rho = rho,
      state_covs = state_covs,
      min_clusters = 1L,
      connectivity = connectivity
    )

    min_pct <- (tree$K0_reached / tree$N0) * 100.0
    cat(sprintf("    [Merge Tree] N0=%d -> K0=%d isolated components (min achievable kappa=%.1f%%).\n",
                tree$N0, tree$K0_reached, min_pct))

    cache[[m_name]] <- list(
      atomic = atomic_res,
      tree = tree
    )
  }

  return(cache)
}


# 2. INTERNAL HELPER FOR CLUSTGEO
.run_clustgeo_internal <- function(data, rho, percent, state_covs) {

  data_cgul <- data
  data_cgul$lat_long <- paste0(data_cgul$latitude, "_", data_cgul$longitude)
  uniq_loc_df <- dplyr::distinct(data_cgul, lat_long, .keep_all = T)

  num_sites <- round(nrow(uniq_loc_df) * percent)

  clustGeo_df_i <- clustGeoSites(
    alpha = rho,
    checklists = uniq_loc_df,
    state_covs = state_covs,
    num_sites = num_sites
  )

  data_cgul$site <- -1
  site_lookup <- clustGeo_df_i[, c("lat_long", "site")]
  data_cgul <- dplyr::left_join(data_cgul, site_lookup, by = "lat_long", suffix = c("", ".new"))

  data_cgul$site <- ifelse(!is.na(data_cgul$site.new), data_cgul$site.new, data_cgul$site)
  data_cgul$site.new <- NULL
  data_cgul$site[is.na(data_cgul$site)] <- -1

  return(data_cgul)
}


# 3. DISPATCHER FUNCTION (Legacy & Baseline Methods)
run_clustering_method <- function(method_name, og_data, state_covs, truth_df = NULL) {

  set.seed(1)

  parts <- strsplit(method_name, "-")[[1]]
  base_method <- parts[1]

  # --- A. Parameter-based methods ---

  if (base_method == "kmSq") {
    rad_m <- as.double(parts[2])
    result_df <- kmsq_sites(og_data, rad_m = rad_m)

    km_area <- plyr::round_any((rad_m / 1000)^2, 0.125, ceiling)
    canonical_name <- paste0(km_area, "-kmSq")

    return(list(name = canonical_name, data = result_df))

  } else if (length(parts) == 2 && parts[2] == "kmSq") {
    area_kmSq <- as.numeric(base_method)
    rad_m <- as.integer(sqrt(area_kmSq) * 1000)
    message(paste("Translating reference method", method_name, "to radius:", rad_m, "m"))
    result_df <- kmsq_sites(og_data, rad_m = rad_m)
    return(list(name = method_name, data = result_df))

  } else if (base_method == "rounded") {
    digits <- as.integer(parts[2])
    rounded_data <- round_lat_long(og_data, rounding_degree = digits)
    result_df <- auk::filter_repeat_visits(
      rounded_data,
      min_obs = 1, max_obs = 1000000, annual_closure = TRUE,
      date_var = "formatted_date", site_vars = c("rounded_locality_id")
    )
    return(list(name = method_name, data = result_df))

  } else if (base_method == "clustGeo" && length(parts) == 3L) {
    rho <- as.double(parts[2]) / 100.0
    percent <- as.double(parts[3]) / 100.0
    result_df <- .run_clustgeo_internal(og_data, rho, percent, state_covs)
    return(list(name = method_name, data = result_df))

  # --- B. Complex methods ---
  } else if (method_name == "DBSC") {
    result_df <- runDBSC(og_data, state_covs)
    return(list(name = "DBSC", data = result_df))

  } else if (method_name == "clustGeo") {
    # Handled per-species inside species_clusters.R
    warning("clustGeo should be invoked via bayesianOptimizedClustGeo() with validation data.")
    return(NULL)

  } else if (is_support_method(method_name)) {
    # Handled per-species inside species_clusters.R via bayesianOptimizedSupport()
    warning(paste(method_name, "is a BO spatial-support method; invoke via bayesianOptimizedSupport()."))
    return(NULL)

  # --- C. Simple/Flag-based methods ---
  } else {
    auk_params <- switch(method_name,
      "1to10"         = list(min_obs = 1, max_obs = 10, site_vars = c("locality_id")),
      "2to10"         = list(min_obs = 2, max_obs = 10, site_vars = c("locality_id")),
      "2to10-sameObs" = list(min_obs = 2, max_obs = 10, site_vars = c("locality_id", "observer_id")),
      "lat-long"      = list(min_obs = 1, max_obs = 1000000, site_vars = c("locality_id")),
      NULL
    )

    if (!is.null(auk_params)) {
      result_df <- auk::filter_repeat_visits(
        og_data,
        min_obs = auk_params$min_obs,
        max_obs = auk_params$max_obs,
        annual_closure = TRUE,
        date_var = "formatted_date",
        site_vars = auk_params$site_vars
      )
      return(list(name = method_name, data = result_df))
    }

    if (method_name == "svs" || method_name == "SVS") {
      result_df <- og_data
      result_df$site <- result_df$checklist_id
      return(list(name = "SVS", data = result_df))
    }

    if (method_name == "one_UL" || method_name == "1-per-UL") {
      df_1_UL_t <- auk::filter_repeat_visits(
        og_data, min_obs = 1, max_obs = 1000000, annual_closure = TRUE,
        date_var = "formatted_date", site_vars = c("locality_id")
      )
      result_df <- df_1_UL_t %>% group_by(site) %>% filter(row_number() == 1) %>% ungroup()
      return(list(name = "1-per-UL", data = result_df))
    }

    if (method_name == "reference_clustering" && !is.null(truth_df)) {
      return(list(name = "reference-clustering", data = truth_df))
    }
  }

  warning(paste("No implementation found for method:", method_name))
  return(NULL)
}


# 4. BATCH CLUSTERING WRAPPER (Legacy & Baseline Methods)
get_clusterings <- function(method_names, og_data, state_covs, truth_df = data.frame()) {

  results <- list()

  for (method_config_name in method_names) {

    cat(paste("--- Running clustering for:", method_config_name, "---\n"))

    clustering_result <- run_clustering_method(
      method_config_name,
      og_data,
      state_covs,
      truth_df
    )

    if (!is.null(clustering_result)) {
      results[[clustering_result$name]] <- clustering_result$data
      cat(paste("--- Completed. Stored result as:", clustering_result$name, "---\n"))
    }
  }

  return(results)
}