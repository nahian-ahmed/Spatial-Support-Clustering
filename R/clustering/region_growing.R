########################################
# Budgeted Region Growing Atomic Support
# Covariate-Guided Partitioning (Section 4.1)
########################################

library(sf)
library(terra)
library(Matrix)
library(igraph)


#' Internal helper: map observations to valid raster cells and group coincident cells
.rg_extract_atomic_seeds <- function(
    checklists_df,
    cov_raster,
    state_covs = names(cov_raster),
    crs_points = 4326
) {
  if (nrow(checklists_df) == 0L) {
    stop("checklists_df is empty.")
  }

  target_crs <- terra::crs(cov_raster)

  pts_sf <- sf::st_as_sf(
    checklists_df,
    coords = c("longitude", "latitude"),
    crs = crs_points,
    remove = FALSE
  )
  pts_proj <- sf::st_transform(pts_sf, crs = target_crs)
  coords_proj <- sf::st_coordinates(pts_proj)

  cell_ids <- terra::cellFromXY(cov_raster, coords_proj)

  valid_idx <- !is.na(cell_ids)
  if (any(valid_idx)) {
    cov_vals <- terra::extract(cov_raster[[state_covs]], cell_ids[valid_idx])
    cov_mat <- as.matrix(cov_vals[, state_covs, drop = FALSE])
    valid_idx[valid_idx] <- stats::complete.cases(cov_mat)
  }

  n_dropped <- sum(!valid_idx)
  if (n_dropped > 0L) {
    warning(sprintf(
      "[region_growing] Dropped %d observation(s) falling outside valid raster cells.",
      n_dropped
    ))
  }

  if (!any(valid_idx)) {
    stop("[region_growing] No observations fall on valid (non-NA) raster cells.")
  }

  assigned_df <- checklists_df[valid_idx, , drop = FALSE]
  assigned_df$cell_id <- as.integer(cell_ids[valid_idx])

  unique_cells <- sort(unique(assigned_df$cell_id))
  N0 <- length(unique_cells)

  cell_to_seed <- match(assigned_df$cell_id, unique_cells)
  assigned_df$site <- as.character(cell_to_seed)

  seed_xy <- terra::xyFromCell(cov_raster, unique_cells)
  n_pts <- as.integer(tabulate(cell_to_seed, nbins = N0))

  seeds_df <- data.frame(
    site = as.character(seq_len(N0)),
    cell_id = unique_cells,
    x = seed_xy[, 1],
    y = seed_xy[, 2],
    n_points = n_pts,
    stringsAsFactors = FALSE
  )

  return(list(
    data = assigned_df,
    seeds = seeds_df
  ))
}


#' Internal helper: collect valid active cells within Euclidean radius of any seed
.rg_get_active_cells <- function(cov_raster, seed_cells, radius_m, state_covs) {
  nr <- nrow(cov_raster)
  nc <- ncol(cov_raster)
  r_res <- terra::res(cov_raster)
  res_x <- r_res[1]
  res_y <- r_res[2]

  max_dr <- as.integer(floor(radius_m / res_y))
  max_dc <- as.integer(floor(radius_m / res_x))

  offsets <- expand.grid(dr = -max_dr:max_dr, dc = -max_dc:max_dc)
  dist_sq <- (offsets$dr * res_y)^2 + (offsets$dc * res_x)^2
  offsets <- offsets[dist_sq <= (radius_m^2 + 1e-9), , drop = FALSE]

  seed_rc <- terra::rowColFromCell(cov_raster, seed_cells)
  N0 <- length(seed_cells)
  n_off <- nrow(offsets)

  # Chunk if N0 * n_off is large to keep peak memory small
  chunk_size <- max(1L, as.integer(floor(2e7 / max(n_off, 1L))))
  cell_chunks <- vector("list", ceiling(N0 / chunk_size))
  chunk_idx <- 1L

  for (start_i in seq(1L, N0, by = chunk_size)) {
    end_i <- min(N0, start_i + chunk_size - 1L)
    sub_rc <- seed_rc[start_i:end_i, , drop = FALSE]
    m <- nrow(sub_rc)

    all_r <- rep(sub_rc[, 1], each = n_off) + rep(offsets$dr, times = m)
    all_c <- rep(sub_rc[, 2], each = n_off) + rep(offsets$dc, times = m)

    in_bounds <- (all_r >= 1L) & (all_r <= nr) & (all_c >= 1L) & (all_c <= nc)
    cand <- (all_r[in_bounds] - 1L) * nc + all_c[in_bounds]
    cell_chunks[[chunk_idx]] <- unique(cand)
    chunk_idx <- chunk_idx + 1L
  }

  active_cells <- sort(unique(c(unlist(cell_chunks, use.names = FALSE), seed_cells)))

  # Extract standardized covariates only for active cells and drop NA cells
  cov_df <- terra::extract(cov_raster[[state_covs]], active_cells)
  X_act <- as.matrix(cov_df[, state_covs, drop = FALSE])
  valid <- stats::complete.cases(X_act)

  active_cells <- as.integer(active_cells[valid])
  X_act <- X_act[valid, , drop = FALSE]

  return(list(
    active_cells = active_cells,
    X_act = X_act
  ))
}


#' Internal helper: build undirected edges and geographic step lengths on active subgraph
.rg_build_active_edges <- function(cov_raster, active_cells, connectivity = 8L) {
  nr <- nrow(cov_raster)
  nc <- ncol(cov_raster)
  n_cells <- terra::ncell(cov_raster)
  r_res <- terra::res(cov_raster)
  res_x <- r_res[1]
  res_y <- r_res[2]

  n_act <- length(active_cells)
  act_rc <- terra::rowColFromCell(cov_raster, active_cells)
  act_r <- act_rc[, 1]
  act_c <- act_rc[, 2]

  # O(1) lookup from global cell ID -> local active index (0 if inactive)
  cell_to_local <- integer(n_cells)
  cell_to_local[active_cells] <- seq_len(n_act)

  # Half-neighborhood directions (undirected graph: each edge generated once)
  if (connectivity == 4L) {
    dirs <- list(c(0L, 1L), c(1L, 0L))
  } else if (connectivity == 8L) {
    dirs <- list(c(0L, 1L), c(1L, 0L), c(1L, 1L), c(1L, -1L))
  } else {
    stop("connectivity must be 4 or 8.")
  }

  u_list <- vector("list", length(dirs))
  v_list <- vector("list", length(dirs))
  step_list <- vector("list", length(dirs))

  for (d_i in seq_along(dirs)) {
    dr <- dirs[[d_i]][1]
    dc <- dirs[[d_i]][2]
    step_len <- sqrt((dr * res_y)^2 + (dc * res_x)^2)

    nr_nbr <- act_r + dr
    nc_nbr <- act_c + dc
    in_b <- (nr_nbr >= 1L) & (nr_nbr <= nr) & (nc_nbr >= 1L) & (nc_nbr <= nc)
    if (!any(in_b)) next

    u_cand <- which(in_b)
    nbr_global <- (nr_nbr[u_cand] - 1L) * nc + nc_nbr[u_cand]
    v_cand <- cell_to_local[nbr_global]
    keep <- v_cand > 0L

    if (any(keep)) {
      u_list[[d_i]] <- u_cand[keep]
      v_list[[d_i]] <- v_cand[keep]
      step_list[[d_i]] <- rep(step_len, sum(keep))
    }
  }

  return(list(
    u = unlist(u_list, use.names = FALSE),
    v = unlist(v_list, use.names = FALSE),
    step_len = unlist(step_list, use.names = FALSE)
  ))
}


#' Estimate Atomic Spatial Supports via Budgeted Region Growing
#'
#' Expands simultaneously from all N_0 atomic seed cells via multi-source
#' Dijkstra on the covariate-weighted grid graph with edge cost
#' e_{uv} = ||c_u - c_v||_2 * (1 + gamma * r(x_u, x_v)), halted at travel budget B <= R_max.
#'
#' @param checklists_df Data frame containing `longitude` and `latitude` (WGS84).
#' @param cov_raster Projected, standardized `terra::SpatRaster` (meters).
#' @param R_max Maximum spatial reach in meters.
#' @param B Travel budget in meters (constrained to B <= R_max; defaults to R_max).
#' @param gamma Covariate resistance sensitivity (>= 0; gamma = 0 recovers discrete Voronoi).
#' @param state_covs Covariate layer names used for edge resistance.
#' @param connectivity Grid connectivity: `4L` or `8L` (default `8L`).
#' @param dissimilarity_fn Optional function `f(X_u, X_v)` returning a non-negative
#'   numeric vector of local covariate dissimilarities. Defaults to Euclidean distance.
#' @param return_geoms Logical; if `TRUE`, polygonizes binary atomic supports into `sf`.
#' @param crs_points CRS of input checklist coordinates (default 4326 / WGS84).
#'
#' @return Named list `(data, W, seeds, geoms, meta)`.
region_growing_atomic_support <- function(
    checklists_df,
    cov_raster,
    R_max = 200,
    B = R_max,
    gamma = 1.0,
    state_covs = names(cov_raster),
    connectivity = 8L,
    dissimilarity_fn = NULL,
    return_geoms = FALSE,
    crs_points = 4326
) {
  connectivity <- as.integer(connectivity)
  if (!connectivity %in% c(4L, 8L)) {
    stop("connectivity must be 4 or 8.")
  }
  if (!is.numeric(R_max) || length(R_max) != 1L || R_max < 0) {
    stop("R_max must be a non-negative scalar.")
  }
  if (!is.numeric(B) || length(B) != 1L || B < 0) {
    stop("B must be a non-negative scalar.")
  }
  if (!is.numeric(gamma) || length(gamma) != 1L || gamma < 0) {
    stop("gamma must be a non-negative scalar.")
  }
  if (B > R_max) {
    warning(sprintf(
      "[region_growing] B (%.2f) exceeds R_max (%.2f); capping B at R_max to enforce bounded reach.",
      B, R_max
    ))
    B <- R_max
  }

  n_cells <- terra::ncell(cov_raster)
  r_res <- terra::res(cov_raster)
  cell_area_km2 <- (r_res[1] / 1000) * (r_res[2] / 1000)

  # --- 1. Group coincident observations into N_0 atomic seed cells ---
  seed_res <- .rg_extract_atomic_seeds(
    checklists_df = checklists_df,
    cov_raster = cov_raster,
    state_covs = state_covs,
    crs_points = crs_points
  )
  assigned_df <- seed_res$data
  seeds_df <- seed_res$seeds
  N0 <- nrow(seeds_df)

  # --- 2. Extract active subgraph within reach B ---
  # Since e_{uv} >= ||c_u - c_v||_2, no cell beyond Euclidean distance B is reachable
  act_res <- .rg_get_active_cells(
    cov_raster = cov_raster,
    seed_cells = seeds_df$cell_id,
    radius_m = B,
    state_covs = state_covs
  )
  active_cells <- act_res$active_cells
  X_act <- act_res$X_act
  n_act <- length(active_cells)

  seed_local_idx <- match(seeds_df$cell_id, active_cells)
  is_seed <- logical(n_act)
  is_seed[seed_local_idx] <- TRUE

  # --- 3. Build covariate-weighted active graph ---
  edges <- .rg_build_active_edges(cov_raster, active_cells, connectivity = connectivity)
  n_edges <- length(edges$u)

  unassigned <- N0 + 1L
  owner <- rep(unassigned, n_act)
  owner[seed_local_idx] <- seq_len(N0)

  if (n_edges > 0L && B > 0) {
    if (gamma == 0) {
      r_uv <- numeric(n_edges)
    } else if (is.null(dissimilarity_fn)) {
      diff_mat <- X_act[edges$u, , drop = FALSE] - X_act[edges$v, , drop = FALSE]
      r_uv <- sqrt(rowSums(diff_mat * diff_mat))
    } else {
      r_uv <- as.numeric(dissimilarity_fn(
        X_act[edges$u, , drop = FALSE],
        X_act[edges$v, , drop = FALSE]
      ))
      if (any(r_uv < 0 | is.na(r_uv))) {
        stop("dissimilarity_fn must return non-negative finite values.")
      }
    }

    edge_cost <- edges$step_len * (1.0 + gamma * r_uv)

    # --- 4. Multi-source Dijkstra via super-source node ---
    # Positive base_offset ensures strictly positive edge weights for Dijkstra
    base_offset <- 1.0
    v0 <- n_act + 1L
    el <- rbind(
      cbind(edges$u, edges$v),
      cbind(rep(v0, N0), seed_local_idx)
    )
    w_all <- c(edge_cost, rep(base_offset, N0))

    g_plus <- igraph::graph_from_edgelist(el, directed = FALSE)
    d_all <- as.numeric(igraph::distances(
      g_plus,
      v = v0,
      weights = w_all,
      algorithm = "dijkstra"
    ))
    d_cost <- d_all[seq_len(n_act)] - base_offset
    d_cost[seed_local_idx] <- 0.0

    # --- 5. Deterministic ownership along the tight shortest-path DAG ---
    tol <- 1e-9 * max(1.0, B)
    reachable <- is.finite(d_cost) & (d_cost <= B + tol)

    # Expand undirected edges into directed edges u -> v pointing strictly downhill in distance
    dir_u <- c(edges$u, edges$v)
    dir_v <- c(edges$v, edges$u)
    dir_w <- c(edge_cost, edge_cost)

    valid_dir <- reachable[dir_u] & reachable[dir_v] & (!is_seed[dir_v]) & (d_cost[dir_u] < d_cost[dir_v])
    if (any(valid_dir)) {
      du <- dir_u[valid_dir]
      dv <- dir_v[valid_dir]
      cand_dist <- d_cost[du] + dir_w[valid_dir]

      # Minimum incoming path cost for each reachable non-seed vertex
      o_dist <- order(dv, cand_dist)
      dv_s <- dv[o_dist]
      cd_s <- cand_dist[o_dist]
      first_v <- !duplicated(dv_s)

      min_in <- rep(Inf, n_act)
      min_in[dv_s[first_v]] <- cd_s[first_v]

      # Keep all tight optimal predecessor edges (preserves exact ties for deterministic breaking)
      is_tight <- cand_dist <= (min_in[dv] + tol)
      tight_u <- du[is_tight]
      tight_v <- dv[is_tight]

      # Vectorized label propagation: tie-break by smallest seed index, strictly preserving contiguity
      repeat {
        cand_owner <- owner[tight_u]
        has_owner <- cand_owner < unassigned
        if (!any(has_owner)) break

        tv <- tight_v[has_owner]
        tc <- cand_owner[has_owner]

        o_own <- order(tv, tc)
        tv_s <- tv[o_own]
        tc_s <- tc[o_own]
        first_own <- !duplicated(tv_s)

        tv_u <- tv_s[first_own]
        tc_u <- tc_s[first_own]

        improved <- tc_u < owner[tv_u]
        if (!any(improved)) break
        owner[tv_u[improved]] <- tc_u[improved]
      }
    }
  }

  # --- 6. Construct binary sparse support matrix W (N_0 x J) ---
  assigned_act <- which(owner < unassigned)
  W <- Matrix::sparseMatrix(
    i = owner[assigned_act],
    j = active_cells[assigned_act],
    x = rep(1.0, length(assigned_act)),
    dims = c(N0, n_cells),
    dimnames = list(seeds_df$site, NULL)
  )

  # Optional polygonization for visualization
  geoms_sf <- NULL
  if (isTRUE(return_geoms)) {
    r_tmp <- terra::rast(cov_raster[[1]])
    terra::values(r_tmp) <- NA_integer_
    r_tmp[active_cells[assigned_act]] <- owner[assigned_act]
    polys <- terra::as.polygons(r_tmp, dissolve = TRUE)
    geoms_sf <- sf::st_as_sf(polys)
    colnames(geoms_sf)[1] <- "site"
    geoms_sf$site <- as.character(geoms_sf$site)
    sf::st_crs(geoms_sf) <- terra::crs(cov_raster)
  }

  return(list(
    data = assigned_df,
    W = W,
    seeds = seeds_df,
    geoms = geoms_sf,
    meta = list(
      method = "region_growing",
      params = list(R_max = R_max, B = B, gamma = gamma, connectivity = connectivity),
      connectivity = connectivity,
      n_seeds = N0,
      n_cells = n_cells,
      nrow = nrow(cov_raster),
      ncol = ncol(cov_raster),
      res = r_res,
      cell_area_km2 = cell_area_km2,
      crs = terra::crs(cov_raster)
    )
  ))
}