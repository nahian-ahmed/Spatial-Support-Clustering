########################################
# Bayesian Optimization Helpers
# ClustGeo + Unified Spatial Support Methods
########################################

library(rBayesianOptimization)
library(dplyr)
library(ClustGeo)
library(unmarked)
library(terra)
library(sf)
library(Matrix)

if (!require(dggridR)) {
  warning("dggridR is required for spatial subsampling but not loaded.")
}


#' Internal helper: precompute 25 reproducible spatial validation folds
.bo_prepare_val_splits <- function(validation_df_ready, hex_m = 100, n_folds = 25L) {
  hex_res_km <- hex_m / 1000
  splits <- vector("list", n_folds)
  for (r in seq_len(n_folds)) {
    splits[[r]] <- spatial_subsample_dataset(validation_df_ready, hex_res_km, r)
  }
  return(splits)
}


#' Internal helper: evaluate fitted occuPPM parameters on precomputed validation folds
.bo_eval_on_val_splits <- function(est_betas, est_alphas, val_splits, state_formula, obs_formula) {
  n_folds <- length(val_splits)
  auc_scores <- rep(NA_real_, n_folds)
  valid_subsamples <- 0L

  for (r in seq_len(n_folds)) {
    sub_df <- val_splits[[r]]
    if (is.null(sub_df) || nrow(sub_df) == 0L) next

    X_state <- model.matrix(state_formula, data = sub_df)
    X_obs <- model.matrix(obs_formula, data = sub_df)

    linear_state <- as.numeric(X_state %*% est_betas)
    linear_state[linear_state > 20] <- 20
    linear_state[linear_state < -20] <- -20

    pred_psi <- 1 - exp(-(exp(linear_state) * sub_df$area_j))
    pred_det <- plogis(as.numeric(X_obs %*% est_alphas))
    pred_prob <- pred_psi * pred_det

    metrics <- calculate_classification_metrics(pred_prob, sub_df$species_observed)
    if (!is.na(metrics$auc)) {
      auc_scores[r] <- metrics$auc
      valid_subsamples <- valid_subsamples + 1L
    }
  }

  mean_auc <- mean(auc_scores, na.rm = TRUE)
  if (is.na(mean_auc) || valid_subsamples == 0L) {
    return(0)
  }
  return(mean_auc)
}


#' Bayesian Optimization for ClustGeo (existing baseline)
bayesianOptimizedClustGeo <- function(
  train_data,
  validation_data,
  state_covs,
  obs_covs,
  cov_tif_albers,
  albers_crs,
  area_raster,
  buffer_m = 200,
  hex_m = 100,
  n_iter = 9,
  n_reps = 3,
  stable_reps = 3,
  lower = -Inf,
  upper = Inf,
  init_lower = -Inf,
  init_upper = Inf,
  validation_df_ready = NULL,
  full_raster_covs = NULL
) {

  # --- 1. CONFIGURATION ---
  init_kappa_values <- c(5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95)
  search_grid <- data.frame(kappa = init_kappa_values)

  # --- 2. PREP DATA (Train) ---
  train_locs <- train_data %>%
    dplyr::distinct(locality_id, latitude, longitude, .keep_all = TRUE)

  df_for_dist <- train_locs
  df_for_dist$latitude  <- as.numeric(scale(df_for_dist$latitude))
  df_for_dist$longitude <- as.numeric(scale(df_for_dist$longitude))

  env_dist <- dist(df_for_dist[, state_covs])
  geo_dist <- dist(df_for_dist[, c("latitude", "longitude")])
  base_tree <- ClustGeo::hclustgeo(env_dist, geo_dist, alpha = 0.5)

  # --- 3. PREP DATA (Validation & Raster Covs) ---
  if (is.null(validation_df_ready)) {
    cat("  [clustGeo] Preparing validation data...\n")
    val_prep <- prepare_test_spatial_structures(
      test_df = validation_data,
      albers_crs = albers_crs,
      buffer_m = buffer_m,
      cov_raster_albers = cov_tif_albers,
      area_raster = area_raster
    )
    validation_df_ready <- val_prep$test_df
  }

  n_obs <- sum(validation_df_ready$species_observed, na.rm = TRUE)
  cat(sprintf(
    "    [Diag] Validation: %d rows, %d detections (%.1f%%)\n",
    nrow(validation_df_ready), n_obs, (n_obs / nrow(validation_df_ready)) * 100
  ))

  if (is.null(full_raster_covs)) {
    full_raster_covs <- as.data.frame(terra::values(cov_tif_albers))[, state_covs, drop = FALSE]
    full_raster_covs[is.na(full_raster_covs)] <- 0
  }

  val_splits <- .bo_prepare_val_splits(validation_df_ready, hex_m = hex_m, n_folds = 25L)

  obs_formula <- as.formula(paste("~", paste(obs_covs, collapse = " + ")))
  state_formula <- as.formula(paste("~", paste(state_covs, collapse = " + ")))

  # --- 4. FITNESS FUNCTION ---
  clustGeo_fit <- function(kappa) {
    w_matrix <- NULL
    umf <- NULL
    fm <- NULL

    tryCatch({
      percent <- kappa / 100.0
      K <- max(2L, as.integer(round(nrow(train_locs) * percent)))
      train_locs$site <- cutree(base_tree, K)

      clust_df <- train_data %>%
        dplyr::select(-any_of("site")) %>%
        dplyr::inner_join(train_locs[, c("locality_id", "site")], by = "locality_id")

      current_geoms <- create_site_geometries(clust_df, cov_tif_albers, buffer_m, "BayesOpt_Temp")
      split_res <- disjoint_site_geometries(current_geoms, clust_df)
      current_geoms <- split_res$geoms
      clust_df <- split_res$data
      w_matrix <- generate_overlap_matrix(current_geoms, cov_tif_albers)

      umf <- prepare_occuPPM_data(train_data, clust_df, w_matrix, obs_covs, full_raster_covs)

      fm <- fit_occuPPM_model(
        umf, state_formula, obs_formula,
        n_reps = n_reps, stable_reps = stable_reps,
        optimizer = "nlminb",
        lower = lower,
        upper = upper,
        init_lower = init_lower,
        init_upper = init_upper
      )

      if (is.null(fm)) {
        return(list(Score = 0, Pred = 0))
      }

      est_alphas <- coef(fm, "det")
      est_betas <- coef(fm, "state")

      rm(w_matrix, umf, fm, current_geoms)
      gc()

      mean_auc <- .bo_eval_on_val_splits(est_betas, est_alphas, val_splits, state_formula, obs_formula)
      return(list(Score = mean_auc, Pred = 0))

    }, error = function(e) {
      if (exists("w_matrix")) rm(w_matrix)
      if (exists("umf")) rm(umf)
      gc()
      return(list(Score = 0, Pred = 0))
    })
  }

  # --- 5. RUN OPTIMIZATION ---
  search_bounds <- list(kappa = c(5, 95))

  res <- rBayesianOptimization::BayesianOptimization(
    FUN = clustGeo_fit,
    bounds = search_bounds,
    init_grid_dt = search_grid,
    init_points = 0,
    n_iter = n_iter,
    acq = "ucb",
    verbose = TRUE
  )

  best_kappa <- as.numeric(res$Best_Par["kappa"])
  final_percent <- best_kappa / 100.0
  final_K <- max(2L, as.integer(round(nrow(train_locs) * final_percent)))
  train_locs$site <- cutree(base_tree, final_K)

  return(list(
    Optimization = res,
    Final_Site_Map = train_locs[, c("locality_id", "site")]
  ))
}


#' Bayesian Optimization for Unified Spatial Support Methods
#'
#' Tunes `kappa` (target clusters as % of N_0) via Bayesian Optimization for
#' `"voronoi"`, `"regionGrowing"`, or `"graphDiffusion"` while holding `rho`
#' and method-specific support hyperparameters fixed.
#'
#' @param method One of `"voronoiTessellations"`, `"regionGrowing"`, `"graphDiffusion"`.
#' @param train_data Training checklists (with current species `species_observed`).
#' @param validation_data Held-out validation checklists (ignored if `validation_df_ready` given).
#' @param state_covs Character vector of state covariate names.
#' @param obs_covs Character vector of observation covariate names.
#' @param cov_tif_albers Standardized projected `terra::SpatRaster`.
#' @param albers_crs Projection string (used if `validation_df_ready` is NULL).
#' @param area_raster Cell area raster (used if `validation_df_ready` is NULL).
#' @param rho Fixed mixing weight in `[0, 1]` for agglomerative merging (default `0.5`).
#' @param R_max Maximum spatial reach in meters (default `500`).
#' @param B Travel budget for `regionGrowing` (defaults to `R_max`).
#' @param gamma Covariate resistance sensitivity for `regionGrowing` (default `1.0`).
#' @param eta Conductance decay sensitivity for `graphDiffusion` (default `1.0`).
#' @param H Diffusion horizon for `graphDiffusion` (`NULL` = `floor(R_max / delta_max)`).
#' @param connectivity Grid connectivity (`4L` or `8L`, default `8L`).
#' @param atomic_res Optional precomputed output from `build_atomic_support()`.
#' @param merge_tree Optional precomputed `support_merge_tree` from `build_merge_tree()`.
#' @param validation_df_ready Optional precomputed validation DF with `area_j`.
#' @param full_raster_covs Optional precomputed `data.frame` of full raster covariates.
#' @param buffer_m Buffer radius for validation geometry preparation if needed.
#' @param hex_m Hexagon resolution (m) for spatial subsampling validation.
#' @param n_iter Number of BO iterations after initial grid.
#' @param n_reps,stable_reps,lower,upper,init_lower,init_upper `occuPPM` fitting controls.
#' @param rebuild_final_geoms Logical; build merged `sf` polygons on final cut if supported.
#'
#' @return Named list `(Optimization, Best_Kappa, Final_Result, History, Params)`.
bayesianOptimizedSupport <- function(
  method = c("voronoiTessellations", "regionGrowing", "graphDiffusion"),
  train_data,
  validation_data,
  state_covs,
  obs_covs,
  cov_tif_albers,
  albers_crs,
  area_raster,
  rho = 0.5,
  R_max = 500,
  B = R_max,
  gamma = 1.0,
  eta = 1.0,
  H = NULL,
  connectivity = 8L,
  atomic_res = NULL,
  merge_tree = NULL,
  validation_df_ready = NULL,
  full_raster_covs = NULL,
  buffer_m = 200,
  hex_m = 100,
  n_iter = 9,
  n_reps = 3,
  stable_reps = 3,
  lower = -Inf,
  upper = Inf,
  init_lower = -Inf,
  init_upper = Inf,
  rebuild_final_geoms = FALSE
) {
  method <- match.arg(method)

  # --- 1. BUILD OR REUSE ATOMIC SUPPORT & MERGE TREE ---
  if (is.null(atomic_res)) {
    cat(sprintf("  [%s] Building atomic supports (R_max=%.0fm)...\n", method, R_max))
    atomic_res <- build_atomic_support(
      method_name = method,
      checklists_df = train_data,
      cov_raster = cov_tif_albers,
      state_covs = state_covs,
      R_max = R_max,
      B = B,
      gamma = gamma,
      eta = eta,
      H = H,
      connectivity = connectivity
    )
  }

  if (is.null(merge_tree)) {
    cat(sprintf("  [%s] Building merge tree (rho=%.2f)...\n", method, rho))
    merge_tree <- build_merge_tree(
      atomic_res = atomic_res,
      cov_raster = cov_tif_albers,
      rho = rho,
      state_covs = state_covs,
      min_clusters = 1L,
      connectivity = connectivity
    )
  }

  N0 <- merge_tree$N0
  K0 <- merge_tree$K0_reached
  kappa_min_achievable <- (K0 / N0) * 100.0

  # --- 2. PREP DATA (Validation & Raster Covs) ---
  if (is.null(validation_df_ready)) {
    cat(sprintf("  [%s] Preparing validation data...\n", method))
    val_prep <- prepare_test_spatial_structures(
      test_df = validation_data,
      albers_crs = albers_crs,
      buffer_m = buffer_m,
      cov_raster_albers = cov_tif_albers,
      area_raster = area_raster
    )
    validation_df_ready <- val_prep$test_df
  }

  n_obs <- sum(validation_df_ready$species_observed, na.rm = TRUE)
  cat(sprintf(
    "    [Diag %s] N0=%d, K0=%d (min kappa=%.1f%%) | Val: %d rows, %d dets (%.1f%%)\n",
    method, N0, K0, kappa_min_achievable,
    nrow(validation_df_ready), n_obs, (n_obs / nrow(validation_df_ready)) * 100
  ))

  if (is.null(full_raster_covs)) {
    full_raster_covs <- as.data.frame(terra::values(cov_tif_albers))[, state_covs, drop = FALSE]
    full_raster_covs[is.na(full_raster_covs)] <- 0
  }

  val_splits <- .bo_prepare_val_splits(validation_df_ready, hex_m = hex_m, n_folds = 25L)

  obs_formula <- as.formula(paste("~", paste(obs_covs, collapse = " + ")))
  state_formula <- as.formula(paste("~", paste(state_covs, collapse = " + ")))
  cell_area_km2 <- atomic_res$meta$cell_area_km2

  # Cache scores by achieved cluster count M so identical cuts do not refit occuPPM
  eval_cache <- new.env(parent = emptyenv())

  # --- 3. FITNESS FUNCTION ---
  support_fit <- function(kappa) {
    umf <- NULL
    fm <- NULL
    cut_res <- NULL
    w_area <- NULL

    tryCatch({
      M_target <- max(1L, as.integer(round(N0 * (kappa / 100.0))))
      M_achieved <- max(K0, min(N0, M_target))
      cache_key <- as.character(M_achieved)

      if (exists(cache_key, envir = eval_cache, inherits = FALSE)) {
        return(list(Score = get(cache_key, envir = eval_cache, inherits = FALSE), Pred = 0))
      }

      cut_res <- cut_merge_tree(
        merge_tree = merge_tree,
        atomic_res = atomic_res,
        M = M_achieved,
        kappa = kappa,
        cov_raster = NULL,
        rebuild_geoms = FALSE
      )

      # Scale fractional support weights [0, 1] to area weights (km^2) for occuPPM
      w_area <- scale_support_to_area(cut_res$W, cov_tif_albers, cell_area_km2 = cell_area_km2)

      umf <- prepare_occuPPM_data(train_data, cut_res$data, w_area, obs_covs, full_raster_covs)

      fm <- fit_occuPPM_model(
        umf, state_formula, obs_formula,
        n_reps = n_reps, stable_reps = stable_reps,
        optimizer = "nlminb",
        lower = lower,
        upper = upper,
        init_lower = init_lower,
        init_upper = init_upper
      )

      if (is.null(fm)) {
        assign(cache_key, 0, envir = eval_cache)
        return(list(Score = 0, Pred = 0))
      }

      est_alphas <- coef(fm, "det")
      est_betas <- coef(fm, "state")

      rm(cut_res, w_area, umf, fm)
      gc()

      mean_auc <- .bo_eval_on_val_splits(est_betas, est_alphas, val_splits, state_formula, obs_formula)
      assign(cache_key, mean_auc, envir = eval_cache)
      return(list(Score = mean_auc, Pred = 0))

    }, error = function(e) {
      if (exists("w_area")) rm(w_area)
      if (exists("umf")) rm(umf)
      gc()
      return(list(Score = 0, Pred = 0))
    })
  }

  # --- 4. CONFIGURE KAPPA SEARCH RANGE & RUN BO ---
  init_kappa_values <- c(5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95)
  kappa_lower <- max(5, ceiling(kappa_min_achievable))
  kappa_upper <- 95

  if (kappa_lower < kappa_upper - 1) {
    if (kappa_lower <= 5) {
      init_k <- init_kappa_values
    } else {
      # Keep the same 11-point initial grid budget within the feasible [kappa_lower, 95] range
      n_distinct_M <- max(2L, as.integer(round(N0 * (kappa_upper / 100.0))) - K0 + 1L)
      n_init <- min(length(init_kappa_values), n_distinct_M)
      init_k <- sort(unique(round(seq(kappa_lower, kappa_upper, length.out = n_init), 2)))
    }
    search_grid <- data.frame(kappa = init_k)

    res <- rBayesianOptimization::BayesianOptimization(
      FUN = support_fit,
      bounds = list(kappa = c(kappa_lower, kappa_upper)),
      init_grid_dt = search_grid,
      init_points = 0,
      n_iter = n_iter,
      acq = "ucb",
      verbose = TRUE
    )

    best_kappa <- as.numeric(res$Best_Par["kappa"])
    hist_df <- as.data.frame(res$History)
    colnames(hist_df)[colnames(hist_df) == "Value"] <- "AUC"
  } else {
    # Fallback when atomic supports are mostly isolated (K0 / N0 >= 94%)
    warning(sprintf(
      "[%s] K0/N0 = %.1f%% leaves no BO range below 95%%; evaluating fallback grid (consider increasing R_max).",
      method, kappa_min_achievable
    ))
    fallback_k <- sort(unique(c(min(100, round(kappa_min_achievable, 2)), 100)))
    scores <- vapply(fallback_k, function(k) support_fit(k)$Score, numeric(1))
    best_idx <- which.max(scores)
    best_kappa <- fallback_k[best_idx]
    hist_df <- data.frame(
      Round = seq_along(fallback_k),
      kappa = fallback_k,
      AUC = scores
    )
    res <- list(
      Best_Par = c(kappa = best_kappa),
      Best_Value = scores[best_idx],
      History = hist_df
    )
  }

  hist_df$rho <- rho
  hist_df$M_achieved <- pmax(K0, pmin(N0, as.integer(round(N0 * (hist_df$kappa / 100.0)))))
  hist_df <- hist_df[, c("Round", "rho", "kappa", "M_achieved", "AUC")]

  # --- 5. BUILD FINAL MERGED RESULT AT BEST KAPPA ---
  final_cut <- cut_merge_tree(
    merge_tree = merge_tree,
    atomic_res = atomic_res,
    kappa = best_kappa,
    cov_raster = cov_tif_albers,
    rebuild_geoms = rebuild_final_geoms
  )

  # Ensure final_cut$data carries current species' species_observed
  if ("species_observed" %in% names(train_data)) {
    obs_lut <- train_data[, c("checklist_id", "species_observed"), drop = FALSE]
    final_cut$data <- final_cut$data %>%
      dplyr::select(-any_of("species_observed")) %>%
      dplyr::inner_join(obs_lut, by = "checklist_id")
  }

  final_cut$W_area <- scale_support_to_area(
    final_cut$W,
    cov_tif_albers,
    cell_area_km2 = cell_area_km2
  )

  return(list(
    Optimization = res,
    Best_Kappa = best_kappa,
    Final_Result = final_cut,
    History = hist_df,
    Params = list(
      method = method,
      rho = rho,
      R_max = R_max,
      B = if (method == "regionGrowing") B else NA_real_,
      gamma = if (method == "regionGrowing") gamma else NA_real_,
      eta = if (method == "graphDiffusion") eta else NA_real_,
      H = if (method == "graphDiffusion") atomic_res$meta$params$H else NA_integer_,
      connectivity = connectivity
    )
  ))
}