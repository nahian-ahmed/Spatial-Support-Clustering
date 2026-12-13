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


#' Internal helper: deterministic stratified Latin Hypercube design in base R
.bo_make_lhs_grid <- function(bounds, n_init, seed = 123L) {
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)

  p_names <- names(bounds)
  d <- length(p_names)
  grid_mat <- matrix(0.0, nrow = n_init, ncol = d)

  for (j in seq_len(d)) {
    lo <- bounds[[j]][1]
    hi <- bounds[[j]][2]
    # Stratified jittered quantiles ensure full-range coverage on every axis
    u_strat <- (sample.int(n_init) - stats::runif(n_init)) / n_init
    grid_mat[, j] <- lo + u_strat * (hi - lo)
  }

  df <- as.data.frame(grid_mat)
  colnames(df) <- p_names
  return(df)
}


#' Internal helper: snap continuous index r_idx in [0.5, L + 0.5] to R_max ladder
.bo_snap_R_max <- function(r_idx, R_max_grid) {
  L <- length(R_max_grid)
  idx <- max(1L, min(L, as.integer(round(r_idx))))
  return(as.numeric(R_max_grid[idx]))
}

#' Internal helper: decode log10_param in [-2, 1] -> [0, 9.99] with optional cache quantization
.bo_decode_support_param <- function(log10_p, param_step = 0.1) {
  lp <- if (!is.null(param_step) && param_step > 0) {
    round(log10_p / param_step) * param_step
  } else {
    log10_p
  }
  lp <- max(-2.0, min(1.0, lp))
  val <- max(0.0, 10^lp - 0.01)
  return(round(val, 4))
}


#' Internal helper: fetch or build (atomic_res, merge_tree) from cross-species cache
.bo_get_or_build_tree <- function(
  method,
  R_max_val,
  param_val,
  train_data,
  cov_tif_albers,
  state_covs,
  rho,
  connectivity,
  tree_cache = NULL,
  max_cache_entries = 250L
) {
  key <- sprintf("%s|R=%.0f|p=%.4f|rho=%.2f|conn=%d",
                 method, R_max_val, param_val, rho, as.integer(connectivity))

  if (!is.null(tree_cache) && exists(key, envir = tree_cache, inherits = FALSE)) {
    return(get(key, envir = tree_cache, inherits = FALSE))
  }

  atomic_res <- build_atomic_support(
    method_name = method,
    checklists_df = train_data,
    cov_raster = cov_tif_albers,
    state_covs = state_covs,
    R_max = R_max_val,
    B = R_max_val,
    gamma = if (method == "regionGrowing") param_val else 1.0,
    eta = if (method == "graphDiffusion") param_val else 1.0,
    H = NULL,
    connectivity = connectivity,
    return_geoms = FALSE
  )

  # Keep only columns needed downstream to keep cached objects lightweight in RAM
  atomic_res$geoms <- NULL
  keep_cols <- intersect(c("checklist_id", "site", "cell_id", "longitude", "latitude"), names(atomic_res$data))
  atomic_res$data <- atomic_res$data[, keep_cols, drop = FALSE]

  merge_tree <- build_merge_tree(
    atomic_res = atomic_res,
    cov_raster = cov_tif_albers,
    rho = rho,
    state_covs = state_covs,
    min_clusters = 1L,
    connectivity = connectivity
  )

  entry <- list(atomic = atomic_res, tree = merge_tree)

  if (!is.null(tree_cache)) {
    if (length(ls(envir = tree_cache)) < max_cache_entries) {
      assign(key, entry, envir = tree_cache)
    }
  }

  return(entry)
}


#' Multi-Parameter Bayesian Optimization for Unified Spatial Support Methods
#'
#' Tunes `(u, R_max)` for `voronoiTessellations` (2D), `(u, R_max, gamma)` for
#' `regionGrowing` (3D), and `(u, R_max, eta)` for `graphDiffusion` (3D),
#' holding `rho` fixed.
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
  R_max_grid = NULL,
  log10_param_bounds = c(-2.0, 1.0),
  param_cache_step = 0.1,
  connectivity = 8L,
  tree_cache = NULL,
  max_cache_entries = 250L,
  validation_df_ready = NULL,
  full_raster_covs = NULL,
  buffer_m = 200,
  hex_m = 100,
  n_init = NULL,
  n_iter = NULL,
  lhs_seed = 123L,
  n_reps = 15,
  stable_reps = 4,
  lower = -Inf,
  upper = Inf,
  init_lower = -Inf,
  init_upper = Inf,
  rebuild_final_geoms = FALSE
) {
  method <- match.arg(method)
  is_3d <- method %in% c("regionGrowing", "graphDiffusion")

  # Default method-specific R_max ladders and BO budgets
  if (is.null(R_max_grid)) {
    R_max_grid <- if (method == "graphDiffusion") {
      c(300, 450, 650, 1000, 1600, 2500)
    } else {
      c(150, 250, 400, 650, 1000, 1600, 2500)
    }
  }
  R_max_grid <- sort(unique(as.numeric(R_max_grid)))

  if (is.null(n_init)) n_init <- if (is_3d) 16L else 12L
  if (is.null(n_iter)) n_iter <- if (is_3d) 34L else 28L

  # --- 1. PREP DATA (Validation & Raster Covs) ---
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
    "    [Diag %s] %dD BO (%d init + %d iter) | R_max in [%.0f, %.0f]m | Val: %d rows, %d dets (%.1f%%)\n",
    method, if (is_3d) 3L else 2L, n_init, n_iter, min(R_max_grid), max(R_max_grid),
    nrow(validation_df_ready), n_obs, (n_obs / nrow(validation_df_ready)) * 100
  ))

  if (is.null(full_raster_covs)) {
    full_raster_covs <- as.data.frame(terra::values(cov_tif_albers))[, state_covs, drop = FALSE]
    full_raster_covs[is.na(full_raster_covs)] <- 0
  }

  val_splits <- .bo_prepare_val_splits(validation_df_ready, hex_m = hex_m, n_folds = 25L)

  obs_formula <- as.formula(paste("~", paste(obs_covs, collapse = " + ")))
  state_formula <- as.formula(paste("~", paste(state_covs, collapse = " + ")))

  # Per-species score cache & detailed round log
  eval_cache <- new.env(parent = emptyenv())
  round_logs <- list()
  round_counter <- 0L

  # Core evaluator shared by 2D and 3D BO wrappers
  eval_candidate <- function(u, r_idx, log10_param = NA_real_) {
    umf <- NULL
    fm <- NULL
    cut_res <- NULL
    w_area <- NULL

    R_max_val <- .bo_snap_R_max(r_idx, R_max_grid)
    param_val <- if (is_3d) .bo_decode_support_param(log10_param, param_cache_step) else 0.0

    score <- 0.0
    N0 <- NA_integer_
    K0 <- NA_integer_
    M_achieved <- NA_integer_
    H_val <- NA_integer_
    cache_hit <- FALSE

    tryCatch({
      entry <- .bo_get_or_build_tree(
        method = method,
        R_max_val = R_max_val,
        param_val = param_val,
        train_data = train_data,
        cov_tif_albers = cov_tif_albers,
        state_covs = state_covs,
        rho = rho,
        connectivity = connectivity,
        tree_cache = tree_cache,
        max_cache_entries = max_cache_entries
      )

      atomic_res <- entry$atomic
      merge_tree <- entry$tree
      N0 <- merge_tree$N0
      K0 <- merge_tree$K0_reached
      cell_area_km2 <- atomic_res$meta$cell_area_km2
      if (method == "graphDiffusion") H_val <- atomic_res$meta$params$H

      # Map normalized merge ratio u in [0, 1] onto feasible [K0, N0]
      u_clamped <- max(0.0, min(1.0, as.numeric(u)))
      M_achieved <- as.integer(round(K0 + u_clamped * (N0 - K0)))
      M_achieved <- max(K0, min(N0, M_achieved))

      eval_key <- sprintf("R=%.0f|p=%.4f|M=%d", R_max_val, param_val, M_achieved)

      if (exists(eval_key, envir = eval_cache, inherits = FALSE)) {
        score <- get(eval_key, envir = eval_cache, inherits = FALSE)
        cache_hit <- TRUE
      } else {
        cut_res <- cut_merge_tree(
          merge_tree = merge_tree,
          atomic_res = atomic_res,
          M = M_achieved,
          cov_raster = NULL,
          rebuild_geoms = FALSE
        )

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

        if (!is.null(fm)) {
          est_alphas <- coef(fm, "det")
          est_betas <- coef(fm, "state")
          score <- .bo_eval_on_val_splits(est_betas, est_alphas, val_splits, state_formula, obs_formula)
        }

        assign(eval_key, score, envir = eval_cache)
        rm(cut_res, w_area, umf, fm)
        gc()
      }
    
    }, error = function(e) {
      warning(sprintf("[%s] eval_candidate error: %s", method, conditionMessage(e)))
      if (exists("w_area")) rm(w_area)
      if (exists("umf")) rm(umf)
      gc()
      score <<- 0.0
    })

    round_counter <<- round_counter + 1L
    realized_kappa <- if (!is.na(N0) && N0 > 0L && !is.na(M_achieved)) {
      round(100.0 * (M_achieved / N0), 2)
    } else {
      NA_real_
    }

    round_logs[[round_counter]] <<- data.frame(
      Round = round_counter,
      rho = rho,
      u = as.numeric(u),
      kappa = realized_kappa,
      N0 = N0,
      K0 = K0,
      M_achieved = M_achieved,
      AUC = score,
      R_max = R_max_val,
      B = if (method == "regionGrowing") R_max_val else NA_real_,
      gamma = if (method == "regionGrowing") param_val else NA_real_,
      eta = if (method == "graphDiffusion") param_val else NA_real_,
      H = H_val,
      cache_hit = cache_hit
    )

    return(list(Score = score, Pred = 0))
  }

  # --- 2. DEFINE BOUNDS, INITIAL LHS GRID, AND RUN BO ---
  r_idx_bounds <- c(0.5, length(R_max_grid) + 0.5)

  if (method == "voronoiTessellations") {
    search_bounds <- list(
      u = c(0.0, 1.0),
      r_idx = r_idx_bounds
    )
    bo_fun <- function(u, r_idx) eval_candidate(u = u, r_idx = r_idx)
  } else if (method == "regionGrowing") {
    search_bounds <- list(
      u = c(0.0, 1.0),
      r_idx = r_idx_bounds,
      log10_gamma = log10_param_bounds
    )
    bo_fun <- function(u, r_idx, log10_gamma) {
      eval_candidate(u = u, r_idx = r_idx, log10_param = log10_gamma)
    }
  } else {
    search_bounds <- list(
      u = c(0.0, 1.0),
      r_idx = r_idx_bounds,
      log10_eta = log10_param_bounds
    )
    bo_fun <- function(u, r_idx, log10_eta) {
      eval_candidate(u = u, r_idx = r_idx, log10_param = log10_eta)
    }
  }

  init_grid <- .bo_make_lhs_grid(search_bounds, n_init = n_init, seed = lhs_seed)

  res <- tryCatch(
    rBayesianOptimization::BayesianOptimization(
      FUN = bo_fun,
      bounds = search_bounds,
      init_grid_dt = init_grid,
      init_points = 0,
      n_iter = n_iter,
      acq = "ucb",
      verbose = TRUE
    ),
    error = function(e) {
      warning(sprintf("[%s] BayesianOptimization halted early: %s", method, conditionMessage(e)))
      return(NULL)
    }
  )

  # --- 3. EXTRACT BEST CONFIGURATION FROM DECODED ROUND LOG ---
  hist_df <- dplyr::bind_rows(round_logs)
  valid_idx <- which(!is.na(hist_df$M_achieved))
  if (nrow(hist_df) == 0L || length(valid_idx) == 0L) {
    warning(sprintf("[%s] No valid BO evaluations completed; returning NULL.", method))
    return(NULL)
  }

  best_idx <- valid_idx[which.max(hist_df$AUC[valid_idx])]
  best_row <- hist_df[best_idx, , drop = FALSE]
  
  best_R_max <- best_row$R_max
  best_param <- if (method == "regionGrowing") {
    best_row$gamma
  } else if (method == "graphDiffusion") {
    best_row$eta
  } else {
    0.0
  }

  best_entry <- .bo_get_or_build_tree(
    method = method,
    R_max_val = best_R_max,
    param_val = best_param,
    train_data = train_data,
    cov_tif_albers = cov_tif_albers,
    state_covs = state_covs,
    rho = rho,
    connectivity = connectivity,
    tree_cache = tree_cache,
    max_cache_entries = max_cache_entries
  )

  # If polygons are needed for Voronoi at the end, rebuild atomic_res with geoms
  final_atomic <- best_entry$atomic
  if (isTRUE(rebuild_final_geoms) && method == "voronoiTessellations" && is.null(final_atomic$geoms)) {
    final_atomic <- build_atomic_support(
      method_name = method,
      checklists_df = train_data,
      cov_raster = cov_tif_albers,
      state_covs = state_covs,
      R_max = best_R_max
    )
  }

  final_cut <- cut_merge_tree(
    merge_tree = best_entry$tree,
    atomic_res = final_atomic,
    M = best_row$M_achieved,
    cov_raster = cov_tif_albers,
    rebuild_geoms = rebuild_final_geoms
  )

  if ("species_observed" %in% names(train_data)) {
    obs_lut <- train_data[, c("checklist_id", "species_observed"), drop = FALSE]
    final_cut$data <- final_cut$data %>%
      dplyr::select(-any_of("species_observed")) %>%
      dplyr::inner_join(obs_lut, by = "checklist_id")
  }

  final_cut$W_area <- scale_support_to_area(
    final_cut$W,
    cov_tif_albers,
    cell_area_km2 = final_atomic$meta$cell_area_km2
  )

  return(list(
    Optimization = res,
    Best_Kappa = best_row$kappa,
    Best_U = best_row$u,
    Final_Result = final_cut,
    History = hist_df,
    Params = list(
      method = method,
      rho = rho,
      u = best_row$u,
      kappa = best_row$kappa,
      M_achieved = best_row$M_achieved,
      K0 = best_row$K0,
      N0 = best_row$N0,
      R_max = best_R_max,
      B = best_row$B,
      gamma = best_row$gamma,
      eta = best_row$eta,
      H = best_row$H,
      connectivity = connectivity
    )
  ))
}