#######################################
# Species Cluster-Based Experiments
# Compares baselines and unified spatial support methods
#######################################

###
# 1. SETUP
###

install_now <- FALSE
if (install_now) {
  options(repos = c(CRAN = "https://cloud.r-project.org/"))
  if (!requireNamespace("devtools", quietly = FALSE)) install.packages("devtools")
  suppressMessages(devtools::install_github("anonymous97331/unmarked", ref = "main", force = TRUE))
}

library(unmarked)
library(dplyr)
library(tidyr)
library(PRROC)
library(terra)
library(Matrix)

source(file.path("R", "utils.R"))
source(file.path("R", "data_helpers.R"))
source(file.path("R", "clustering_helpers.R"))
source(file.path("R", "model_helpers.R"))
source(file.path("R", "analysis_helpers.R"))
source(file.path("R", "plotting_helpers.R"))

set.seed(123)

###
# 2. CONFIGS
###

plot_site_clusters <- TRUE

# Species list
species_names <- c(
  "AMCR", "AMRO", "BAEA", "BKHGRO", "BRCR", "BUTI", "CASC", "CHBCHI",
  "COHA", "HAFL", "HAWO", "HEWA", "MAWA", "MOQU", "NOFL", "NOOW",
  "OLFL", "PAFL", "PAWR", "PIWO", "REHA", "SOSP", "SPTO", "SWTH",
  "WAVI", "WEPE", "WETA", "WIWA", "WRENTI", "YEBCHA", "YEWA"
)

# species_names <- c("COHA", "REHA")
# species_names <- c("COHA")

# Comparison methods
method_names <- c(
  "1to10",
  "2to10",
  "2to10-sameObs",
  "1-kmSq",
  "lat-long",
  "rounded-4",
  "DBSC",
  "clustGeo",
  "voronoiTessellations",
  "regionGrowing",
  "graphDiffusion"
)

# Methods to plot (template snapshot)
methods_to_plot <- c(
  "1to10", "2to10", "2to10-sameObs", "lat-long", "1-kmSq", "rounded-4", "DBSC"
)

methods_to_plot_clustGeo <- c(
  "clustGeo-50-5",
  "clustGeo-50-10",
  "clustGeo-50-20",
  "clustGeo-50-30",
  "clustGeo-50-40",
  "clustGeo-50-50",
  "clustGeo-50-55",
  "clustGeo-50-60",
  "clustGeo-50-70",
  "clustGeo-50-80",
  "clustGeo-50-90",
  "clustGeo-50-95"
)

methods_to_plot_support <- intersect(c("voronoiTessellations", "regionGrowing", "graphDiffusion"), method_names)

# Covariates
state_cov_names <- c("elevation", "TCB", "TCG", "TCW", "TCA")
obs_cov_names <- c("day_of_year", "time_observations_started", "duration_minutes", "effort_distance_km", "number_observers")

# Optimization & Simulation Settings
selected_optimizer <- "nlminb"
n_fit_repeats <- 50
n_test_repeats <- 25
bo_n_iter <- 9


res_m <- 100
buffer_m <- 200
hex_m <- 100

PARAM_LOWER <- -10
PARAM_UPPER <- 10
INIT_LOWER <- -2
INIT_UPPER <- 2



# Support-method BO budgets (init LHS + BO iterations)
support_bo_config <- list(
  voronoiTessellations = list(
    n_init = 12L, n_iter = 28L,
    R_max_grid = c(150, 250, 400, 650, 1000, 1600, 2500)
  ),
  regionGrowing = list(
    n_init = 16L, n_iter = 34L,
    R_max_grid = c(150, 250, 400, 650, 1000, 1600, 2500)
  ),
  graphDiffusion = list(
    n_init = 16L, n_iter = 34L,
    R_max_grid = c(300, 450, 650, 1000, 1600, 2500)
  )
)

support_rho <- 0.5
support_R_max <- 500
support_B <- support_R_max
support_gamma <- 1.0
support_eta <- 1.0
support_H <- NULL              # NULL -> auto floor(R_max / delta_max)
support_connectivity <- 8L

# Visual diagnostic snapshot setting
snapshot_R_max <- 500


min_uniloc_points <- 2
max_uniloc_points <- 10

# Output Directory
output_dir <- file.path("output", "species_experiments", "clusters")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)


###
# 3. PREPROCESS RASTER
###

cat("--- Pre-processing raster data... ---\n")

albers_crs_str <- "+proj=aea +lat_1=42 +lat_2=48 +lon_0=-122 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs"

state_cov_raster_raw <- terra::rast(file.path("state_covariate_raster", "state_covariates.tif"))
terra::crs(state_cov_raster_raw) <- "+proj=longlat +datum=WGS84"
names(state_cov_raster_raw) <- state_cov_names

cov_tif_albers_raw <- terra::project(state_cov_raster_raw, albers_crs_str, method = "bilinear", res = res_m)

standardization_results <- standardize_state_covs(cov_tif_albers_raw)
cov_tif_albers <- standardization_results$raster
state_cov_params <- standardization_results$params
names(cov_tif_albers) <- names(cov_tif_albers_raw)

cell_area_km2 <- (res_m / 1000) * (res_m / 1000)
area_j_raster <- cov_tif_albers[[1]] * 0 + cell_area_km2
names(area_j_raster) <- "area"

full_raster_covs <- as.data.frame(terra::values(cov_tif_albers))[, state_cov_names, drop = FALSE]
full_raster_covs[is.na(full_raster_covs)] <- 0

boundary_shapefile_path <- file.path("state_covariate_raster", "boundary", "boundary.shp")


###
# 4. VERIFY CHECKLIST CONSISTENCY
###
cat("\n###############################################\n")
cat("VERIFYING DATA CONSISTENCY ACROSS SPECIES\n")
cat("###############################################\n")

get_checklist_ids <- function(sp_name, year) {
  filename <- paste0(sp_name, "_zf_filtered_region_", year, ".csv")
  fpath <- file.path("checklist_data", "species", sp_name, filename)
  if (!file.exists(fpath)) stop(paste("File not found:", fpath))

  df <- read.delim(fpath, sep = ",", header = TRUE)
  df <- df[!is.na(df$duration_minutes), ]
  if (year == 2017) {
    df <- df[df$observation_date >= "2017-05-15" & df$observation_date <= "2017-07-09", ]
  } else {
    df <- df[df$observation_date >= "2018-05-15" & df$observation_date <= "2018-07-09", ]
  }
  return(sort(df$checklist_id))
}

cat("Reading reference IDs from first species:", species_names[1], "\n")
ref_train_ids <- get_checklist_ids(species_names[1], 2017)
ref_test_ids <- get_checklist_ids(species_names[1], 2018)

cat("Checking all other species...\n")
for (sp in species_names[-1]) {
  cur_train <- get_checklist_ids(sp, 2017)
  cur_test <- get_checklist_ids(sp, 2018)

  if (!identical(ref_train_ids, cur_train)) stop(paste("Train Checklist IDs do not match for", sp))
  if (!identical(ref_test_ids, cur_test)) stop(paste("Test Checklist IDs do not match for", sp))
}
cat("SUCCESS: All species share identical checklist_ids for Train (2017) and Test (2018) sets.\n")


###
# 5. SPATIAL PROCESSING
###
cat("\n###############################################\n")
cat("RUNNING SPATIAL PROCESSING\n")
cat("Using template species:", species_names[1], "\n")
cat("###############################################\n")

template_species <- species_names[1]

# === 5.1 DATA PREPARATION (Template) ===
cat("--- Preparing Master Train/Test Data Structures ---\n")

train_data_res <- prepare_train_data(
  state_covs = state_cov_names,
  obs_covs = obs_cov_names,
  cov_tif = cov_tif_albers_raw,
  state_standardization_params = state_cov_params,
  placeholder_spec_name = template_species
)

master_train_df <- train_data_res$train_df
full_standardization_params <- train_data_res$standardization_params

master_test_df <- prepare_test_data(
  state_covs = state_cov_names,
  obs_covs = obs_cov_names,
  cov_tif = cov_tif_albers_raw,
  standardization_params = full_standardization_params,
  placeholder_spec_name = template_species
)

# === 5.2 CLUSTERING (Baselines + Filtered Input) ===
cat("--- Computing baseline clusterings ---\n")

baseline_methods <- c("1to10", "lat-long")
spatial_methods <- c(
  "2to10",
  "2to10-sameObs",
  "1-kmSq",
  "rounded-4",
  "DBSC",
  grep("^clustGeo-", method_names, value = TRUE)
)

baseline_run_list <- intersect(method_names, baseline_methods)
spatial_run_list <- intersect(method_names, spatial_methods)

cat("--- Creating Filtered Input for Spatial Clustering (Min 2, Max 10 per Loc) ---\n")

train_df_spatial_input <- master_train_df %>%
  group_by(locality_id) %>%
  filter(n() >= min_uniloc_points) %>%
  slice_sample(n = max_uniloc_points) %>%
  ungroup()

results_baseline <- get_clusterings(baseline_run_list, master_train_df, state_cov_names, NULL)
results_spatial <- get_clusterings(spatial_run_list, train_df_spatial_input, state_cov_names, NULL)
all_clusterings <- c(results_baseline, results_spatial)

cat("--- Computing initial site geometries (legacy methods) ---\n")
all_site_geometries <- list()

for (method_name in names(all_clusterings)) {
  cluster_obj <- all_clusterings[[method_name]]
  cluster_df <- if (is.list(cluster_obj) && "result_df" %in% names(cluster_obj)) {
    cluster_obj$result_df
  } else {
    cluster_obj
  }

  if (!is.null(cluster_df)) {
    all_site_geometries[[method_name]] <- create_site_geometries(cluster_df, cov_tif_albers, buffer_m, method_name)
  }
}

cat("--- Summarizing Stats PRE ---\n")
all_clustering_stats_pre <- list()
stats_pre <- summarize_clusterings(all_clusterings, all_site_geometries, units = "km")
if (nrow(stats_pre) > 0L) {
  stats_pre$species <- "GLOBAL_TEMPLATE"
  all_clustering_stats_pre[[1]] <- stats_pre
}

if (plot_site_clusters) {
  cat("--- Plotting sites (PRE-SPLIT) ---\n")
  if (any(methods_to_plot %in% names(all_clusterings))) {
    plot_sites(
      base_train_df = master_train_df,
      all_clusterings = all_clusterings,
      all_site_geometries = all_site_geometries,
      elevation_raster = cov_tif_albers_raw,
      methods_to_plot = intersect(methods_to_plot, names(all_clusterings)),
      boundary_shp_path = boundary_shapefile_path,
      output_path = file.path(output_dir, "sites_PRE.png"),
      cluster_labels = TRUE
    )
  }
  if (any(methods_to_plot_clustGeo %in% names(all_clusterings))) {
    plot_sites(
      base_train_df = master_train_df,
      all_clusterings = all_clusterings,
      all_site_geometries = all_site_geometries,
      elevation_raster = cov_tif_albers_raw,
      methods_to_plot = intersect(methods_to_plot_clustGeo, names(all_clusterings)),
      boundary_shp_path = boundary_shapefile_path,
      output_path = file.path(output_dir, "sites_clustGeo_PRE.png"),
      cluster_labels = TRUE
    )
  }
}

# === 5.3 SPLIT DISJOINT SITES (Legacy Methods Only) ===
cat("--- Splitting disjoint geometries ---\n")
for (method_name in names(all_site_geometries)) {
  curr_geoms <- all_site_geometries[[method_name]]
  curr_data_obj <- all_clusterings[[method_name]]

  is_list_obj <- is.list(curr_data_obj) && "result_df" %in% names(curr_data_obj)
  curr_data <- if (is_list_obj) curr_data_obj$result_df else curr_data_obj

  split_res <- disjoint_site_geometries(curr_geoms, curr_data)
  all_site_geometries[[method_name]] <- split_res$geoms

  if (is_list_obj) {
    all_clusterings[[method_name]]$result_df <- split_res$data
  } else {
    all_clusterings[[method_name]] <- split_res$data
  }
}

cat("--- Summarizing Stats POST ---\n")
all_clustering_stats_post <- list()
stats_post <- summarize_clusterings(all_clusterings, all_site_geometries, units = "km")
if (nrow(stats_post) > 0L) {
  stats_post$species <- "GLOBAL_TEMPLATE"
  all_clustering_stats_post[[1]] <- stats_post
}

if (plot_site_clusters) {
  cat("--- Plotting sites (POST-SPLIT) ---\n")
  if (any(methods_to_plot %in% names(all_clusterings))) {
    plot_sites(
      base_train_df = master_train_df,
      all_clusterings = all_clusterings,
      all_site_geometries = all_site_geometries,
      elevation_raster = cov_tif_albers_raw,
      methods_to_plot = intersect(methods_to_plot, names(all_clusterings)),
      boundary_shp_path = boundary_shapefile_path,
      output_path = file.path(output_dir, "sites_POST.png"),
      cluster_labels = TRUE
    )
  }
  if (any(methods_to_plot_clustGeo %in% names(all_clusterings))) {
    plot_sites(
      base_train_df = master_train_df,
      all_clusterings = all_clusterings,
      all_site_geometries = all_site_geometries,
      elevation_raster = cov_tif_albers_raw,
      methods_to_plot = intersect(methods_to_plot_clustGeo, names(all_clusterings)),
      boundary_shp_path = boundary_shapefile_path,
      output_path = file.path(output_dir, "sites_clustGeo_POST.png"),
      cluster_labels = TRUE
    )
  }
}

# === 5.4 W MATRICES (Legacy Methods) ===
cat("--- Generating W matrices ---\n")
all_w_matrices <- list()
for (m_name in names(all_site_geometries)) {
  if (!is.null(all_site_geometries[[m_name]])) {
    all_w_matrices[[m_name]] <- generate_overlap_matrix(all_site_geometries[[m_name]], cov_tif_albers)
  }
}
# === 5.4b OPTIONAL DIAGNOSTIC SNAPSHOT FOR UNIFIED SPATIAL SUPPORT METHODS ===
if (plot_site_clusters && length(methods_to_plot_support) > 0L) {
  cat(sprintf("\n--- Plotting unified spatial support snapshot (kappa = 80, R_max = %.0fm) ---\n",
              snapshot_R_max))

  snap_cache <- build_support_merge_cache(
    method_names = methods_to_plot_support,
    checklists_df = train_df_spatial_input,
    cov_raster = cov_tif_albers,
    state_covs = state_cov_names,
    rho = support_rho,
    R_max = snapshot_R_max,
    B = snapshot_R_max,
    gamma = support_gamma,
    eta = support_eta,
    H = support_H,
    connectivity = support_connectivity,
    verify = TRUE
  )

  snap_clusts <- list()
  snap_geoms <- list()
  snap_ws <- list()

  for (m_name in names(snap_cache)) {
    cut_snap <- cut_merge_tree(
      merge_tree = snap_cache[[m_name]]$tree,
      atomic_res = snap_cache[[m_name]]$atomic,
      kappa = 80,
      cov_raster = cov_tif_albers,
      rebuild_geoms = (m_name != "graphDiffusion")
    )
    snap_clusts[[m_name]] <- cut_snap$data
    snap_geoms[[m_name]] <- cut_snap$geoms
    snap_ws[[m_name]] <- scale_support_to_area(cut_snap$W, cov_tif_albers)
  }

  plot_sites(
    base_train_df = master_train_df,
    all_clusterings = snap_clusts,
    all_site_geometries = snap_geoms,
    elevation_raster = cov_tif_albers_raw,
    methods_to_plot = names(snap_clusts),
    boundary_shp_path = boundary_shapefile_path,
    output_path = file.path(output_dir, "sites_support_kappa80.png"),
    cluster_labels = TRUE,
    all_w_matrices = snap_ws,
    ncol = 3L
  )

  rm(snap_cache, snap_clusts, snap_geoms, snap_ws, cut_snap)
  gc()
}

# === 5.5 TEST & VALIDATION SPATIAL STRUCTURES (Precomputed ONCE) ===
cat("--- Preparing Test Structures ---\n")
test_structures <- prepare_test_spatial_structures(
  test_df = master_test_df,
  albers_crs = albers_crs_str,
  buffer_m = buffer_m,
  cov_raster_albers = cov_tif_albers,
  area_raster = area_j_raster
)
master_test_df_ready <- test_structures$test_df
w_matrix_test <- test_structures$w_matrix

# Precompute BO validation spatial structures ONCE (shared across all species & BO methods)
has_bo_method <- ("clustGeo" %in% method_names) || any(vapply(method_names, is_support_method, logical(1)))
master_val_df_ready <- NULL
if (has_bo_method) {
  cat("--- Preparing Shared BO Validation Spatial Structures ---\n")
  master_val_df <- master_train_df %>%
    dplyr::filter(!checklist_id %in% train_df_spatial_input$checklist_id)

  val_structures <- prepare_test_spatial_structures(
    test_df = master_val_df,
    albers_crs = albers_crs_str,
    buffer_m = buffer_m,
    cov_raster_albers = cov_tif_albers,
    area_raster = area_j_raster
  )
  master_val_df_ready <- val_structures$test_df
}


###
# 6. MODEL FITTING LOOP (Per Species)
###

all_param_results <- list()
all_pred_results <- list()
all_bayesopt_history <- list()
all_support_bo_history <- list()
all_bo_clustering_stats <- list()

get_species_obs_df <- function(sp_name, year) {
  filename <- paste0(sp_name, "_zf_filtered_region_", year, ".csv")
  fpath <- file.path("checklist_data", "species", sp_name, filename)
  df <- read.delim(fpath, sep = ",", header = TRUE)
  df <- df[!is.na(df$duration_minutes), ]
  if (year == 2017) {
    df <- df[df$observation_date >= "2017-05-15" & df$observation_date <= "2017-07-09", ]
  } else {
    df <- df[df$observation_date >= "2018-05-15" & df$observation_date <= "2018-07-09", ]
  }
  return(df[, c("checklist_id", "species_observed")])
}

obs_formula <- as.formula(paste("~", paste(obs_cov_names, collapse = " + ")))
state_formula <- as.formula(paste("~", paste(state_cov_names, collapse = " + ")))

# Persistent cross-species (atomic + merge_tree) caches, one per support method
support_tree_caches <- setNames(
  lapply(methods_to_plot_support, function(...) new.env(parent = emptyenv())),
  methods_to_plot_support
)

cat("\n###############################################\n")
cat("STARTING SPECIES MODEL FITTING LOOP\n")
cat("###############################################\n")

for (species_name in species_names) {

  cat(sprintf("\n>>> PROCESSING SPECIES: %s\n", species_name))

  # --- Update Train Data ---
  spec_train_obs <- get_species_obs_df(species_name, 2017)
  current_train_df <- master_train_df
  current_train_df$species_observed <- NULL
  current_train_df <- inner_join(current_train_df, spec_train_obs, by = "checklist_id")

  # --- Update Shared BO Spatial Input & Validation Data ---
  current_spatial_input <- NULL
  current_val_df_ready <- NULL
  if (has_bo_method) {
    current_spatial_input <- train_df_spatial_input %>%
      select(-any_of("species_observed")) %>%
      inner_join(spec_train_obs, by = "checklist_id")

    current_val_df_ready <- master_val_df_ready %>%
      select(-any_of("species_observed")) %>%
      inner_join(spec_train_obs, by = "checklist_id")
  }

  # --- Update Test Data ---
  spec_test_obs <- get_species_obs_df(species_name, 2018)
  current_test_df <- master_test_df_ready
  current_test_df$species_observed <- NULL
  current_test_df <- inner_join(current_test_df, spec_test_obs, by = "checklist_id")

  cat(sprintf("Training Points: %d; Test Points: %d\n", nrow(spec_train_obs), nrow(spec_test_obs)))

  # --- Regenerate Test Splits ---
  test_splits_list <- list()
  for (r in 1:n_test_repeats) {
    test_splits_list[[r]] <- spatial_subsample_dataset(current_test_df, hex_m / 1000, r)
  }

  # --- FIT MODELS ---
  for (method_name in method_names) {

    cat(sprintf("  - Method: %s... ", method_name))

    clust_df <- NULL
    w_matrix <- NULL

    if (method_name == "clustGeo") {
      cat("  Optimizing kappa... ")

      opt_result_list <- bayesianOptimizedClustGeo(
        train_data = current_spatial_input,
        validation_data = NULL,
        state_covs = state_cov_names,
        obs_covs = obs_cov_names,
        cov_tif_albers = cov_tif_albers,
        albers_crs = albers_crs_str,
        area_raster = area_j_raster,
        buffer_m = buffer_m,
        hex_m = hex_m,
        n_iter = bo_n_iter,
        n_reps = n_fit_repeats,
        stable_reps = n_fit_repeats,
        lower = PARAM_LOWER,
        upper = PARAM_UPPER,
        init_lower = INIT_LOWER,
        init_upper = INIT_UPPER,
        validation_df_ready = current_val_df_ready,
        full_raster_covs = full_raster_covs
      )

      history_df <- opt_result_list$Optimization$History
      history_df$rho <- 0.5
      history_df$species <- species_name
      colnames(history_df)[colnames(history_df) == "Value"] <- "AUC"
      history_df <- history_df[, c("species", "Round", "rho", "kappa", "AUC")]
      all_bayesopt_history[[length(all_bayesopt_history) + 1]] <- history_df

      best_rho <- 0.5
      best_kappa <- as.numeric(opt_result_list$Optimization$Best_Par["kappa"])
      cat(sprintf("[Rho: %.2f, Kappa: %.2f] ", best_rho, best_kappa))

      site_lookup <- opt_result_list$Final_Site_Map
      clust_df <- left_join(current_spatial_input, site_lookup, by = "locality_id")

      current_geoms <- create_site_geometries(clust_df, cov_tif_albers, buffer_m, "BayesOpt_Temp")
      split_res <- disjoint_site_geometries(current_geoms, clust_df)
      current_geoms <- split_res$geoms
      clust_df <- split_res$data

      w_matrix <- generate_overlap_matrix(current_geoms, cov_tif_albers)

      bo_stat <- summarize_clusterings(
        all_clusterings = setNames(list(clust_df), method_name),
        all_site_geometries = setNames(list(current_geoms), method_name),
        units = "km"
      )
      if (nrow(bo_stat) > 0L) {
        bo_stat$species <- species_name
        all_bo_clustering_stats[[length(all_bo_clustering_stats) + 1]] <- bo_stat
      }
      rm(current_geoms, split_res)

    } else if (is_support_method(method_name)) {
      cfg <- support_bo_config[[method_name]]
      cat(sprintf("  Optimizing (%s)... ", method_name))

      opt_res <- bayesianOptimizedSupport(
        method = method_name,
        train_data = current_spatial_input,
        validation_data = NULL,
        state_covs = state_cov_names,
        obs_covs = obs_cov_names,
        cov_tif_albers = cov_tif_albers,
        albers_crs = albers_crs_str,
        area_raster = area_j_raster,
        rho = support_rho,
        R_max_grid = cfg$R_max_grid,
        connectivity = support_connectivity,
        tree_cache = support_tree_caches[[method_name]],
        max_cache_entries = 250L,
        validation_df_ready = current_val_df_ready,
        full_raster_covs = full_raster_covs,
        buffer_m = buffer_m,
        hex_m = hex_m,
        n_init = cfg$n_init,
        n_iter = cfg$n_iter,
        n_reps = n_fit_repeats,
        stable_reps = n_fit_repeats,
        lower = PARAM_LOWER,
        upper = PARAM_UPPER,
        init_lower = INIT_LOWER,
        init_upper = INIT_UPPER,
        rebuild_final_geoms = FALSE
      )

      if (is.null(opt_res)) {
        cat("BO FAILED.\n")
        next
      }

      # Keep every round's actual decoded parameters (do NOT overwrite with winning Params)
      hist_df <- opt_res$History
      hist_df$species <- species_name
      hist_df$method <- method_name
      hist_df <- hist_df[, c(
        "species", "method", "Round", "rho", "u", "kappa", "N0", "K0",
        "M_achieved", "AUC", "R_max", "B", "gamma", "eta", "H", "cache_hit"
      )]
      all_support_bo_history[[length(all_support_bo_history) + 1]] <- hist_df

      final_res <- opt_res$Final_Result
      clust_df <- final_res$data
      w_matrix <- final_res$W_area

      cat(sprintf(
        "[R_max: %.0fm, u: %.2f, Kappa: %.1f%%, M: %d, gamma: %s, eta: %s, hits: %d/%d] ",
        opt_res$Params$R_max, opt_res$Params$u, opt_res$Best_Kappa, nrow(w_matrix),
        ifelse(is.na(opt_res$Params$gamma), "NA", sprintf("%.3f", opt_res$Params$gamma)),
        ifelse(is.na(opt_res$Params$eta), "NA", sprintf("%.3f", opt_res$Params$eta)),
        sum(hist_df$cache_hit, na.rm = TRUE), nrow(hist_df)
      ))

      bo_stat <- summarize_clusterings(
        all_clusterings = setNames(list(clust_df), method_name),
        all_site_geometries = NULL,
        units = "km",
        all_w_matrices = setNames(list(w_matrix), method_name)
      )
      if (nrow(bo_stat) > 0L) {
        bo_stat$species <- species_name
        all_bo_clustering_stats[[length(all_bo_clustering_stats) + 1]] <- bo_stat
      }
      rm(opt_res, final_res)

    } else {
      global_clust_obj <- all_clusterings[[method_name]]
      if (is.list(global_clust_obj) && "result_df" %in% names(global_clust_obj)) {
        clust_df <- global_clust_obj$result_df
      } else {
        clust_df <- global_clust_obj
      }

      if (!is.null(clust_df)) {
        clust_df$species_observed <- NULL
        clust_df <- inner_join(clust_df, spec_train_obs, by = "checklist_id")
      }

      w_matrix <- all_w_matrices[[method_name]]
    }

    if (is.null(w_matrix) || is.null(clust_df)) {
      cat("Skipping (No W matrix or cluster data)\n")
      next
    }

    # --- Prepare UMF & Fit occuPPM ---
    umf <- prepare_occuPPM_data(current_train_df, clust_df, w_matrix, obs_cov_names, full_raster_covs)

    fm <- fit_occuPPM_model(
      umf, state_formula, obs_formula,
      n_reps = n_fit_repeats, stable_reps = n_fit_repeats,
      optimizer = selected_optimizer, lower = PARAM_LOWER, upper = PARAM_UPPER,
      init_lower = INIT_LOWER, init_upper = INIT_UPPER
    )

    if (is.null(fm)) {
      cat("FAILED.\n")
      rm(umf)
      gc()
      next
    }

    # --- Save Parameters ---
    est_alphas <- coef(fm, "det")
    est_betas <- coef(fm, "state")

    state_col_names <- c("state_intercept", state_cov_names)
    obs_col_names <- c("obs_intercept", obs_cov_names)

    param_row <- data.frame(
      species = species_name,
      method = method_name,
      nll = fm@negLogLike,
      convergence = 0
    )
    for (i in seq_along(state_col_names)) param_row[[state_col_names[i]]] <- est_betas[i]
    for (i in seq_along(obs_col_names)) param_row[[obs_col_names[i]]] <- est_alphas[i]

    all_param_results[[length(all_param_results) + 1]] <- param_row

    # --- Predict & Test ---
    for (repeat_num in 1:n_test_repeats) {
      test_df <- test_splits_list[[repeat_num]]

      X_state <- model.matrix(state_formula, data = test_df)
      X_obs <- model.matrix(obs_formula, data = test_df)

      pred_psi <- 1 - exp(-(exp(X_state %*% est_betas) * test_df$area_j))
      pred_det <- plogis(X_obs %*% est_alphas)
      pred_obs_prob <- pred_psi * pred_det

      metrics <- calculate_classification_metrics(pred_obs_prob, test_df$species_observed)

      all_pred_results[[length(all_pred_results) + 1]] <- data.frame(
        species = species_name,
        method = method_name,
        test_repeat = repeat_num,
        auc = metrics$auc,
        auprc = metrics$auprc
      )
    }

    cat("Done.\n")

    rm(umf, fm)
    gc()

  } # End Method Loop

  rm(test_splits_list, current_train_df, current_test_df, spec_train_obs, spec_test_obs,
     current_spatial_input, current_val_df_ready)
  gc()


  # --- Per-species checkpoint save ---
  if (length(all_param_results) > 0L) {
    write.csv(dplyr::bind_rows(all_param_results), file.path(output_dir, "estimated_parameters.csv"), row.names = FALSE)
  }
  if (length(all_pred_results) > 0L) {
    write.csv(dplyr::bind_rows(all_pred_results), file.path(output_dir, "predictive_performance.csv"), row.names = FALSE)
  }
  if (length(all_bo_clustering_stats) > 0L) {
    write.csv(dplyr::bind_rows(all_bo_clustering_stats), file.path(output_dir, "bo_clustering_stats.csv"), row.names = FALSE)
  }
  if (length(all_bayesopt_history) > 0L) {
    tmp_cg <- dplyr::bind_rows(all_bayesopt_history)[, c("species", "Round", "rho", "kappa", "AUC")]
    write.csv(tmp_cg, file.path(output_dir, "clustGeo_params.csv"), row.names = FALSE)
  }
  if (length(all_support_bo_history) > 0L) {
    write.csv(dplyr::bind_rows(all_support_bo_history), file.path(output_dir, "BayesOptSupport_params.csv"), row.names = FALSE)
  }

} # End Species Loop

# Save Final Results
write.csv(dplyr::bind_rows(all_param_results), file.path(output_dir, "estimated_parameters.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(all_pred_results), file.path(output_dir, "predictive_performance.csv"), row.names = FALSE)
if (length(all_clustering_stats_pre) > 0L) {
  write.csv(dplyr::bind_rows(all_clustering_stats_pre), file.path(output_dir, "clustering_stats_PRE.csv"), row.names = FALSE)
}
if (length(all_clustering_stats_post) > 0L) {
  write.csv(dplyr::bind_rows(all_clustering_stats_post), file.path(output_dir, "clustering_stats_POST.csv"), row.names = FALSE)
}
if (length(all_bo_clustering_stats) > 0L) {
  write.csv(dplyr::bind_rows(all_bo_clustering_stats), file.path(output_dir, "bo_clustering_stats.csv"), row.names = FALSE)
}

# Save BayesOptClustGeo History
if (length(all_bayesopt_history) > 0L) {
  full_history_df <- dplyr::bind_rows(all_bayesopt_history)
  full_history_df <- full_history_df[, c("species", "Round", "rho", "kappa", "AUC")]
  write.csv(full_history_df, file.path(output_dir, "clustGeo_params.csv"), row.names = FALSE)
}

# Save Unified Spatial Support BO History (voronoi, regionGrowing, graphDiffusion)
if (length(all_support_bo_history) > 0L) {
  full_support_hist <- dplyr::bind_rows(all_support_bo_history)
  write.csv(full_support_hist, file.path(output_dir, "BayesOptSupport_params.csv"), row.names = FALSE)
}

cat("Done.\n")