########################################
# Bounded Voronoi Atomic Support
# Geometric Partitioning (Section 4.1)
########################################

library(sf)
library(terra)
library(Matrix)
library(dplyr)


#' Internal helper: map observations to valid raster cells and group coincident cells
.vt_extract_atomic_seeds   <- function(
    checklists_df,
    cov_raster,
    state_covs = names(cov_raster),
    seed_mode = c("point_mean", "cell_centroid"),
    crs_points = 4326
) {
  seed_mode <- match.arg(seed_mode)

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

  # Validate that points fall inside raster extent and on non-NA covariate cells
  valid_idx <- !is.na(cell_ids)
  if (any(valid_idx)) {
    cov_vals <- terra::extract(cov_raster[[state_covs]], cell_ids[valid_idx])
    cov_mat <- as.matrix(cov_vals[, state_covs, drop = FALSE])
    valid_cov <- stats::complete.cases(cov_mat)
    valid_idx[valid_idx] <- valid_cov
  }

  n_dropped <- sum(!valid_idx)
  if (n_dropped > 0L) {
    warning(sprintf(
      "[voronoi_tessellations] Dropped %d observation(s) falling outside valid raster cells.",
      n_dropped
    ))
  }

  if (!any(valid_idx)) {
    stop("[voronoi_tessellations] No observations fall on valid (non-NA) raster cells.")
  }

  assigned_df <- checklists_df[valid_idx, , drop = FALSE]
  assigned_df$cell_id <- as.integer(cell_ids[valid_idx])
  x_proj <- coords_proj[valid_idx, 1]
  y_proj <- coords_proj[valid_idx, 2]

  # Deterministic ordering of unique seed cells
  unique_cells <- sort(unique(assigned_df$cell_id))
  N0 <- length(unique_cells)

  cell_to_seed <- match(assigned_df$cell_id, unique_cells)
  assigned_df$site <- as.character(cell_to_seed)

  if (seed_mode == "cell_centroid") {
    seed_xy <- terra::xyFromCell(cov_raster, unique_cells)
    seed_x <- seed_xy[, 1]
    seed_y <- seed_xy[, 2]
  } else {
    # Mean of projected observations within each cell (guaranteed inside Omega_{j_k} by convexity)
    seed_x <- as.numeric(tapply(x_proj, cell_to_seed, mean))
    seed_y <- as.numeric(tapply(y_proj, cell_to_seed, mean))
  }

  n_pts <- as.integer(tabulate(cell_to_seed, nbins = N0))

  seeds_df <- data.frame(
    site = as.character(seq_len(N0)),
    cell_id = unique_cells,
    x = seed_x,
    y = seed_y,
    n_points = n_pts,
    stringsAsFactors = FALSE
  )

  return(list(
    data = assigned_df,
    seeds = seeds_df
  ))
}


#' Estimate Atomic Spatial Supports via Bounded Voronoi Tessellations
#'
#' Constructs interior-disjoint Voronoi polygons around unique observation seed
#' cells, clips each polygon by a disc of radius R_max, and computes exact
#' fractional areal overlap w_{kj}^{(0)} = Area(V_tilde_k \cap Omega_j) / Area(Omega_j).
#'
#' @param checklists_df Data frame containing `longitude` and `latitude` (WGS84).
#' @param cov_raster Projected `terra::SpatRaster` (e.g., Albers in meters).
#' @param R_max Maximum spatial reach radius (in raster CRS units, i.e., meters).
#' @param state_covs Covariate layer names used to validate non-NA raster cells.
#' @param seed_mode `"point_mean"` (mean coordinates of observations in cell) or
#'   `"cell_centroid"` (center of grid cell).
#' @param n_quad_segs Number of segments per quadrant for circular reach discs.
#' @param crs_points CRS of input checklist coordinates (default 4326 / WGS84).
#'
#' @return Named list `(data, W, seeds, geoms, meta)`.
voronoi_tessellations_atomic_support <- function(
    checklists_df,
    cov_raster,
    R_max = 200,
    state_covs = names(cov_raster),
    seed_mode = c("point_mean", "cell_centroid"),
    n_quad_segs = 16L,
    crs_points = 4326
) {
  seed_mode <- match.arg(seed_mode)

  if (!is.numeric(R_max) || length(R_max) != 1L || R_max <= 0) {
    stop("R_max must be a single strictly positive number.")
  }

  target_crs <- sf::st_crs(terra::crs(cov_raster))
  n_cells <- terra::ncell(cov_raster)
  r_res <- terra::res(cov_raster)
  cell_area_km2 <- (r_res[1] / 1000) * (r_res[2] / 1000)

  # --- 1. Group coincident observations into N_0 atomic seed cells ---
  seed_res <- .vt_extract_atomic_seeds(
    checklists_df = checklists_df,
    cov_raster = cov_raster,
    state_covs = state_covs,
    seed_mode = seed_mode,
    crs_points = crs_points
  )
  assigned_df <- seed_res$data
  seeds_df <- seed_res$seeds
  N0 <- nrow(seeds_df)

  seeds_sf <- sf::st_as_sf(seeds_df, coords = c("x", "y"), crs = target_crs, remove = FALSE)
  discs_sfc <- sf::st_buffer(sf::st_geometry(seeds_sf), dist = R_max, nQuadSegs = n_quad_segs)

  # --- 2. Build bounded Voronoi polygons V_tilde_k = V_k \cap B(s_tilde_k, R_max) ---
  if (N0 == 1L) {
    bounded_sfc <- discs_sfc
  } else {
    bb <- sf::st_bbox(seeds_sf)
    pad <- max(R_max * 3, max(r_res) * 5)
    env_bb <- c(
      xmin = unname(bb["xmin"]) - pad,
      ymin = unname(bb["ymin"]) - pad,
      xmax = unname(bb["xmax"]) + pad,
      ymax = unname(bb["ymax"]) + pad
    )
    env_sfc <- sf::st_as_sfc(sf::st_bbox(env_bb, crs = target_crs))

    # dTolerance = 0 preserves exact interior-disjoint boundaries (no simplification artifacts)
    vor_raw <- sf::st_voronoi(
      sf::st_union(sf::st_geometry(seeds_sf)),
      envelope = env_sfc,
      dTolerance = 0
    )
    tiles_sfc <- sf::st_collection_extract(vor_raw, type = "POLYGON")
    sf::st_crs(tiles_sfc) <- target_crs

    # Map each seed k to its unique Voronoi tile (st_voronoi order is not guaranteed)
    hit_list <- sf::st_intersects(seeds_sf, tiles_sfc)
    tile_idx <- integer(N0)
    for (k in seq_len(N0)) {
      if (length(hit_list[[k]]) >= 1L) {
        tile_idx[k] <- hit_list[[k]][1L]
      } else {
        tile_idx[k] <- sf::st_nearest_feature(seeds_sf[k, ], tiles_sfc)
      }
    }
    tiles_matched <- tiles_sfc[tile_idx]

    # O(N_0) elementwise intersection of each tile with its own R_max disc
    bounded_list <- vector("list", N0)
    for (k in seq_len(N0)) {
      g <- sf::st_intersection(tiles_matched[[k]], discs_sfc[[k]])
      if (inherits(g, "GEOMETRYCOLLECTION")) {
        g_poly <- sf::st_collection_extract(sf::st_sfc(g, crs = target_crs), "POLYGON")
        g <- sf::st_union(g_poly)[[1]]
      }
      bounded_list[[k]] <- g
    }
    bounded_sfc <- sf::st_make_valid(sf::st_sfc(bounded_list, crs = target_crs))
  }

  geoms_sf <- sf::st_sf(
    site = seeds_df$site,
    geometry = bounded_sfc
  )

  # --- 3. Exact areal overlap with grid cells ---
  geoms_vect <- terra::vect(geoms_sf)
  overlap_df <- terra::extract(
    cov_raster[[1]],
    geoms_vect,
    cells = TRUE,
    exact = TRUE,
    ID = TRUE
  )

  # Filter to valid cells across all state covariates and strictly positive overlap
  val_col <- names(cov_raster)[1]
  keep <- !is.na(overlap_df[[val_col]]) & !is.na(overlap_df$fraction) & (overlap_df$fraction > 1e-12)
  overlap_df <- overlap_df[keep, , drop = FALSE]

  if (length(state_covs) > 1L && nrow(overlap_df) > 0L) {
    u_cells <- unique(overlap_df$cell)
    u_vals <- terra::extract(cov_raster[[state_covs]], u_cells)
    valid_u <- u_cells[stats::complete.cases(as.matrix(u_vals[, state_covs, drop = FALSE]))]
    overlap_df <- overlap_df[overlap_df$cell %in% valid_u, , drop = FALSE]
  }

  # --- 4. Construct sparse fractional support matrix W (N_0 x J) ---
  W <- Matrix::sparseMatrix(
    i = overlap_df$ID,
    j = overlap_df$cell,
    x = pmin(overlap_df$fraction, 1.0),
    dims = c(N0, n_cells),
    dimnames = list(seeds_df$site, NULL)
  )

  # Guard against tiny floating-point overshoot (e.g., 1 + 1e-8) on shared boundary cells
  col_sums <- Matrix::colSums(W)
  over_cols <- which(col_sums > 1.0)
  if (length(over_cols) > 0L) {
    scale_vec <- rep(1.0, n_cells)
    scale_vec[over_cols] <- 1.0 / col_sums[over_cols]
    W <- W %*% Matrix::Diagonal(x = scale_vec)
    W <- as(W, "dgCMatrix")
    rownames(W) <- seeds_df$site
  }

  return(list(
    data = assigned_df,
    W = W,
    seeds = seeds_df,
    geoms = geoms_sf,
    meta = list(
      method = "voronoi_tessellations",
      params = list(R_max = R_max, seed_mode = seed_mode, n_quad_segs = n_quad_segs),
      connectivity = 8L,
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