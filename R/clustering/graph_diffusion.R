########################################
# Truncated Graph Diffusion Atomic Support
# Multi-Path Covariate-Guided Partitioning (Section 4.1)
########################################

library(sf)
library(terra)
library(Matrix)


#' Internal helper: map observations to valid raster cells and group coincident cells
.gd_extract_atomic_seeds <- function(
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
      "[graph_diffusion] Dropped %d observation(s) falling outside valid raster cells.",
      n_dropped
    ))
  }

  if (!any(valid_idx)) {
    stop("[graph_diffusion] No observations fall on valid (non-NA) raster cells.")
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


#' Internal helper: collect valid active cells within Euclidean radius R_max of any seed
.gd_get_active_cells <- function(cov_raster, seed_cells, radius_m, state_covs) {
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


#' Internal helper: build undirected edges on active subgraph
.gd_build_active_edges <- function(cov_raster, active_cells, connectivity = 8L) {
  nr <- nrow(cov_raster)
  nc <- ncol(cov_raster)
  n_cells <- terra::ncell(cov_raster)

  n_act <- length(active_cells)
  act_rc <- terra::rowColFromCell(cov_raster, active_cells)
  act_r <- act_rc[, 1]
  act_c <- act_rc[, 2]

  cell_to_local <- integer(n_cells)
  cell_to_local[active_cells] <- seq_len(n_act)

  if (connectivity == 4L) {
    dirs <- list(c(0L, 1L), c(1L, 0L))
  } else if (connectivity == 8L) {
    dirs <- list(c(0L, 1L), c(1L, 0L), c(1L, 1L), c(1L, -1L))
  } else {
    stop("connectivity must be 4 or 8.")
  }

  u_list <- vector("list", length(dirs))
  v_list <- vector("list", length(dirs))

  for (d_i in seq_along(dirs)) {
    dr <- dirs[[d_i]][1]
    dc <- dirs[[d_i]][2]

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
    }
  }

  return(list(
    u = unlist(u_list, use.names = FALSE),
    v = unlist(v_list, use.names = FALSE)
  ))
}


#' Estimate Atomic Spatial Supports via Truncated Graph Diffusion
#'
#' Forms an absorbing random-walk transition matrix P on the active subgraph
#' V_act with edge conductances a_{uv} = exp(-eta * ||x_u - x_v||_2^2) and
#' propagates U^{(H)} = P^H U^{(0)} for H <= floor(R_max / delta_max) steps.
#'
#' @param checklists_df Data frame containing `longitude` and `latitude` (WGS84).
#' @param cov_raster Projected, standardized `terra::SpatRaster` (meters).
#' @param R_max Maximum spatial reach in meters.
#' @param eta Conductance decay sensitivity (>= 0; eta = 0 gives uniform random walk).
#' @param H Finite diffusion horizon (integer steps). If `NULL`, defaults to
#'   `floor(R_max / delta_max)`. Values exceeding `floor(R_max / delta_max)` are
#'   capped to strictly enforce bounded reach.
#' @param state_covs Covariate layer names used for edge conductances.
#' @param connectivity Grid connectivity: `4L` or `8L` (default `8L`).
#' @param crs_points CRS of input checklist coordinates (default 4326 / WGS84).
#'
#' @return Named list `(data, W, seeds, geoms, meta)`.
graph_diffusion_atomic_support <- function(
    checklists_df,
    cov_raster,
    R_max = 200,
    eta = 1.0,
    H = NULL,
    state_covs = names(cov_raster),
    connectivity = 8L,
    crs_points = 4326
) {
  connectivity <- as.integer(connectivity)
  if (!connectivity %in% c(4L, 8L)) {
    stop("connectivity must be 4 or 8.")
  }
  if (!is.numeric(R_max) || length(R_max) != 1L || R_max < 0) {
    stop("R_max must be a non-negative scalar.")
  }
  if (!is.numeric(eta) || length(eta) != 1L || eta < 0) {
    stop("eta must be a non-negative scalar.")
  }

  n_cells <- terra::ncell(cov_raster)
  r_res <- terra::res(cov_raster)
  cell_area_km2 <- (r_res[1] / 1000) * (r_res[2] / 1000)

  # Maximum single-step edge length delta_max determines the reach-safe horizon H_max
  delta_max <- if (connectivity == 4L) {
    max(r_res[1], r_res[2])
  } else {
    sqrt(r_res[1]^2 + r_res[2]^2)
  }
  H_max <- as.integer(floor(R_max / delta_max))

  if (is.null(H)) {
    H <- H_max
  } else {
    H <- as.integer(H)
    if (is.na(H) || H < 0L) {
      stop("H must be a non-negative integer or NULL.")
    }
    if (H > H_max) {
      warning(sprintf(
        "[graph_diffusion] H (%d) exceeds floor(R_max / delta_max) = %d; capping H at %d to enforce bounded reach.",
        H, H_max, H_max
      ))
      H <- H_max
    }
  }

  # --- 1. Group coincident observations into N_0 atomic seed cells ---
  seed_res <- .gd_extract_atomic_seeds(
    checklists_df = checklists_df,
    cov_raster = cov_raster,
    state_covs = state_covs,
    crs_points = crs_points
  )
  assigned_df <- seed_res$data
  seeds_df <- seed_res$seeds
  N0 <- nrow(seeds_df)

  # --- 2. Extract active subgraph V_act within Euclidean distance R_max ---
  act_res <- .gd_get_active_cells(
    cov_raster = cov_raster,
    seed_cells = seeds_df$cell_id,
    radius_m = R_max,
    state_covs = state_covs
  )
  active_cells <- act_res$active_cells
  X_act <- act_res$X_act
  n_act <- length(active_cells)

  seed_local_idx <- match(seeds_df$cell_id, active_cells)
  is_seed <- logical(n_act)
  is_seed[seed_local_idx] <- TRUE

  # --- 3. Initialize seed indicator matrix U^(0) (|V_act| x N_0) ---
  U <- Matrix::sparseMatrix(
    i = seed_local_idx,
    j = seq_len(N0),
    x = rep(1.0, N0),
    dims = c(n_act, N0)
  )

  # --- 4. Build absorbing transition matrix P and propagate H steps ---
  if (H > 0L) {
    edges <- .gd_build_active_edges(cov_raster, active_cells, connectivity = connectivity)
    n_edges <- length(edges$u)

    if (n_edges > 0L) {
      if (eta == 0) {
        a_uv <- rep(1.0, n_edges)
      } else {
        diff_mat <- X_act[edges$u, , drop = FALSE] - X_act[edges$v, , drop = FALSE]
        d2 <- rowSums(diff_mat * diff_mat)
        a_uv <- exp(-eta * d2)
      }

      # Directed transitions out of non-seed cells only (seeds are strictly absorbing)
      dir_i <- c(edges$u, edges$v)
      dir_j <- c(edges$v, edges$u)
      dir_a <- c(a_uv, a_uv)

      keep <- (!is_seed[dir_i]) & (dir_a > 0)
      if (any(keep)) {
        A_nonseed <- Matrix::sparseMatrix(
          i = dir_i[keep],
          j = dir_j[keep],
          x = dir_a[keep],
          dims = c(n_act, n_act)
        )
        row_sums <- Matrix::rowSums(A_nonseed)
        inv_deg <- ifelse(row_sums > 0, 1.0 / row_sums, 0.0)
        P_nonseed <- Matrix::Diagonal(x = inv_deg) %*% A_nonseed
      } else {
        P_nonseed <- Matrix::sparseMatrix(
          i = integer(0), j = integer(0), x = numeric(0),
          dims = c(n_act, n_act)
        )
      }

      P_seed <- Matrix::sparseMatrix(
        i = seed_local_idx,
        j = seed_local_idx,
        x = rep(1.0, N0),
        dims = c(n_act, n_act)
      )
      P <- as(P_nonseed + P_seed, "dgCMatrix")

      for (step in seq_len(H)) {
        U <- P %*% U
      }
      U <- Matrix::drop0(U)

      # Guard against tiny floating-point overshoot (> 1) on row sums
      rs <- Matrix::rowSums(U)
      over_rows <- which(rs > 1.0)
      if (length(over_rows) > 0L) {
        scale_vec <- rep(1.0, n_act)
        scale_vec[over_rows] <- 1.0 / rs[over_rows]
        U <- Matrix::Diagonal(x = scale_vec) %*% U
      }
    }
  }

  # --- 5. Map U^(H) (|V_act| x N_0) to global sparse support W (N_0 x J) ---
  u_trip <- Matrix::summary(U)
  W <- Matrix::sparseMatrix(
    i = u_trip$j,
    j = active_cells[u_trip$i],
    x = u_trip$x,
    dims = c(N0, n_cells),
    dimnames = list(seeds_df$site, NULL)
  )

  return(list(
    data = assigned_df,
    W = W,
    seeds = seeds_df,
    geoms = NULL,
    meta = list(
      method = "graph_diffusion",
      params = list(
        R_max = R_max,
        eta = eta,
        H = H,
        H_max = H_max,
        delta_max = delta_max,
        connectivity = connectivity
      ),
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