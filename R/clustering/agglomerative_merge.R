########################################
# Contiguity-Constrained Agglomerative Merging
# Shared Bottom-Up Clustering Stage (Section 4.2)
########################################

library(Matrix)
library(terra)
library(sf)
library(dplyr)
library(igraph)


#' Internal helper: build symmetric cell adjacency (I + A_cell) on active grid cells
.am_build_cell_adjacency <- function(cov_raster, active_cells, connectivity = 8L) {
  connectivity <- as.integer(connectivity)
  if (!connectivity %in% c(4L, 8L)) {
    stop("connectivity must be 4 or 8.")
  }

  nr <- nrow(cov_raster)
  nc <- ncol(cov_raster)
  n_cells <- terra::ncell(cov_raster)
  n_act <- length(active_cells)

  act_rc <- terra::rowColFromCell(cov_raster, active_cells)
  act_r <- act_rc[, 1]
  act_c <- act_rc[, 2]

  cell_to_local <- integer(n_cells)
  cell_to_local[active_cells] <- seq_len(n_act)

  dirs <- if (connectivity == 4L) {
    list(c(0L, 1L), c(1L, 0L))
  } else {
    list(c(0L, 1L), c(1L, 0L), c(1L, 1L), c(1L, -1L))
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

  u_all <- unlist(u_list, use.names = FALSE)
  v_all <- unlist(v_list, use.names = FALSE)

  # Include self-loops (I) so B %*% (I + A_cell) %*% t(B) captures both
  # shared positively weighted cells (u == v) and neighboring cells ((u, v) in E)
  diag_idx <- seq_len(n_act)
  A_cell_plus_I <- Matrix::sparseMatrix(
    i = c(diag_idx, u_all, v_all),
    j = c(diag_idx, v_all, u_all),
    x = 1.0,
    dims = c(n_act, n_act)
  )

  return(list(
    A_cell_plus_I = A_cell_plus_I,
    edge_u = u_all,
    edge_v = v_all
  ))
}


#' Internal helper: compute standardized coordinates and covariates on active cells
.am_prepare_active_features <- function(
    cov_raster,
    active_cells,
    state_covs = names(cov_raster),
    coord_scale = c("zscore", "isotropic"),
    standardize_covs = FALSE
) {
  coord_scale <- match.arg(coord_scale)

  # 1. Cell centroid coordinates c_j -> c_tilde_j
  xy_act <- terra::xyFromCell(cov_raster, active_cells)
  cx <- xy_act[, 1] - mean(xy_act[, 1])
  cy <- xy_act[, 2] - mean(xy_act[, 2])

  if (coord_scale == "zscore") {
    sd_x <- stats::sd(xy_act[, 1])
    sd_y <- stats::sd(xy_act[, 2])
    cx_tilde <- if (!is.na(sd_x) && sd_x > 0) cx / sd_x else rep(0.0, length(cx))
    cy_tilde <- if (!is.na(sd_y) && sd_y > 0) cy / sd_y else rep(0.0, length(cy))
  } else {
    v_x <- stats::var(xy_act[, 1])
    v_y <- stats::var(xy_act[, 2])
    s_iso <- sqrt(mean(c(v_x, v_y), na.rm = TRUE))
    cx_tilde <- if (!is.na(s_iso) && s_iso > 0) cx / s_iso else rep(0.0, length(cx))
    cy_tilde <- if (!is.na(s_iso) && s_iso > 0) cy / s_iso else rep(0.0, length(cy))
  }
  C_tilde <- cbind(cx_tilde, cy_tilde)

  # 2. Cell covariates x_tilde_j
  cov_df <- terra::extract(cov_raster[[state_covs]], active_cells)
  X_tilde <- as.matrix(cov_df[, state_covs, drop = FALSE])
  if (anyNA(X_tilde)) {
    warning("[agglomerative_merge] NA covariate values detected in active support cells; replacing with 0.")
    X_tilde[is.na(X_tilde)] <- 0.0
  }

  if (isTRUE(standardize_covs)) {
    for (d in seq_len(ncol(X_tilde))) {
      sd_d <- stats::sd(X_tilde[, d])
      mu_d <- mean(X_tilde[, d])
      X_tilde[, d] <- if (!is.na(sd_d) && sd_d > 0) (X_tilde[, d] - mu_d) / sd_d else 0.0
    }
  }

  return(list(
    C_tilde = C_tilde,
    X_tilde = X_tilde
  ))
}


#' Build Contiguity-Constrained Agglomerative Merge Tree
#'
#' Runs bottom-up contiguity-constrained Ward-like merging from the N_0 atomic
#' clusters produced by `voronoi_tessellations_atomic_support()`, `region_growing_atomic_support()`,
#' or `graph_diffusion_atomic_support()`. The returned merge tree can be cut at
#' any target cluster count M via `cut_merge_tree()` without re-running merges.
#'
#' @param atomic_res Output list `(data, W, seeds, geoms, meta)` from an atomic
#'   support estimator.
#' @param cov_raster Projected, standardized `terra::SpatRaster` used to build `atomic_res`.
#' @param rho Convex mixing weight in `[0, 1]` balancing geographic compactness
#'   (`rho`) against environmental homogeneity (`1 - rho`).
#' @param state_covs Covariate layer names used for environmental dissimilarity.
#' @param min_clusters Stop merging once `min_clusters` remain (default `1L`,
#'   which builds the complete tree down to the K_0 isolated components).
#' @param connectivity Grid connectivity (`4L` or `8L`). Defaults to
#'   `atomic_res$meta$connectivity` (or `8L` if unavailable).
#' @param coord_scale Coordinate standardization method: `"zscore"` or `"isotropic"`.
#' @param standardize_covs Logical; set `TRUE` only if `cov_raster` is not already
#'   z-score standardized.
#'
#' @return A `support_merge_tree` list containing merge history and metadata.
build_merge_tree <- function(
    atomic_res,
    cov_raster,
    rho = 0.5,
    state_covs = names(cov_raster),
    min_clusters = 1L,
    connectivity = NULL,
    coord_scale = c("zscore", "isotropic"),
    standardize_covs = FALSE,
    adj_mode = c("auto", "positive", "dominant")
) {
  coord_scale <- match.arg(coord_scale)

  if (!is.numeric(rho) || length(rho) != 1L || is.na(rho) || rho < 0 || rho > 1) {
    stop("rho must be a numeric scalar in [0, 1].")
  }

  min_clusters <- max(1L, as.integer(min_clusters))

  if (is.null(connectivity)) {
    connectivity <- if (!is.null(atomic_res$meta$connectivity)) {
      as.integer(atomic_res$meta$connectivity)
    } else {
      8L
    }
  } else {
    connectivity <- as.integer(connectivity)
  }

  W0 <- Matrix::drop0(methods::as(atomic_res$W, "dgCMatrix"))
  N0 <- nrow(W0)

  if (N0 == 0L) {
    stop("[agglomerative_merge] Atomic support matrix W has 0 rows.")
  }

  # Early return for trivial 1-cluster case
  if (N0 == 1L || min_clusters >= N0) {
    empty_hist <- data.frame(
      step = integer(0),
      cluster_a = integer(0),
      cluster_b = integer(0),
      new_cluster = integer(0),
      height = numeric(0),
      n_clusters_after = integer(0)
    )
    return(structure(
      list(
        N0 = N0,
        K0_reached = N0,
        min_clusters_target = min_clusters,
        exhausted_adjacencies = (N0 == 1L),
        rho = rho,
        connectivity = connectivity,
        merge_history = empty_hist
      ),
      class = "support_merge_tree"
    ))
  }

  # --- 1. Restrict to positively supported active cells ---
  col_nnz <- Matrix::colSums(W0 > 0)
  active_cells <- which(col_nnz > 0)
  W_act <- W0[, active_cells, drop = FALSE]

  # Support mass m_i = sum_j w_{ij}
  m0 <- as.numeric(Matrix::rowSums(W_act))
  if (any(m0 <= 0)) {
    stop("[agglomerative_merge] Detected atomic cluster(s) with non-positive support mass.")
  }

  # --- 2. Compute initial weighted centroids c_bar_i and covariate means x_bar_i ---
  feat <- .am_prepare_active_features(
    cov_raster = cov_raster,
    active_cells = active_cells,
    state_covs = state_covs,
    coord_scale = coord_scale,
    standardize_covs = standardize_covs
  )
  C_tilde <- feat$C_tilde
  X_tilde <- feat$X_tilde
  D <- ncol(X_tilde)

  c0 <- as.matrix(W_act %*% C_tilde) / m0
  x0 <- as.matrix(W_act %*% X_tilde) / m0

  # --- 3. Compute exact initial cluster adjacency ---
  adj_mode <- match.arg(adj_mode)
  resolved_adj_mode <- if (adj_mode == "auto") {
    if (identical(atomic_res$meta$method, "graph_diffusion")) "dominant" else "positive"
  } else {
    adj_mode
  }

  if (resolved_adj_mode == "dominant") {
    # Map each active cell to its single highest-weight atomic cluster to prevent tail leapfrogging
    trip_act <- Matrix::summary(W_act)
    trip_act <- trip_act[trip_act$x > 0, , drop = FALSE]
    ord <- order(trip_act$j, -trip_act$x, trip_act$i)
    trip_top <- trip_act[ord, , drop = FALSE]
    trip_top <- trip_top[!duplicated(trip_top$j), , drop = FALSE]

    B <- Matrix::sparseMatrix(
      i = trip_top$i,
      j = trip_top$j,
      x = 1.0,
      dims = dim(W_act)
    )
  } else {
    B <- W_act
    B@x <- rep(1.0, length(B@x))
  }

  cell_adj <- .am_build_cell_adjacency(cov_raster, active_cells, connectivity = connectivity)
  Adj_mat <- B %*% cell_adj$A_cell_plus_I %*% Matrix::t(B)
  Adj_upper <- Matrix::summary(Matrix::triu(Adj_mat, k = 1L))

  n_init_edges <- nrow(Adj_upper)
  if (n_init_edges == 0L) {
    empty_hist <- data.frame(
      step = integer(0),
      cluster_a = integer(0),
      cluster_b = integer(0),
      new_cluster = integer(0),
      height = numeric(0),
      n_clusters_after = integer(0)
    )
    return(structure(
      list(
        N0 = N0,
        K0_reached = N0,
        min_clusters_target = min_clusters,
        exhausted_adjacencies = TRUE,
        rho = rho,
        connectivity = connectivity,
        merge_history = empty_hist
      ),
      class = "support_merge_tree"
    ))
  }

  # --- 4. Initialize cluster state arrays and adjacency lists ---
  max_id <- 2L * N0 - 1L
  active <- logical(max_id)
  active[seq_len(N0)] <- TRUE

  mass <- numeric(max_id)
  mass[seq_len(N0)] <- m0

  c_mean <- matrix(0.0, nrow = max_id, ncol = 2L)
  c_mean[seq_len(N0), ] <- c0

  x_mean <- matrix(0.0, nrow = max_id, ncol = D)
  x_mean[seq_len(N0), ] <- x0

  # Build initial adjacency lists for 1..N0
  u_init <- as.integer(Adj_upper$i)
  v_init <- as.integer(Adj_upper$j)

  adj <- vector("list", max_id)
  deg_u <- split(v_init, u_init)
  deg_v <- split(u_init, v_init)
  for (nm in names(deg_u)) {
    id <- as.integer(nm)
    adj[[id]] <- deg_u[[nm]]
  }
  for (nm in names(deg_v)) {
    id <- as.integer(nm)
    adj[[id]] <- if (is.null(adj[[id]])) deg_v[[nm]] else c(adj[[id]], deg_v[[nm]])
  }

  # --- 5. Compute initial Ward-like dissimilarities Delta(C_a, C_b) ---
  d2_c <- (c_mean[u_init, 1L] - c_mean[v_init, 1L])^2 +
          (c_mean[u_init, 2L] - c_mean[v_init, 2L])^2
  d2_x <- numeric(n_init_edges)
  for (d in seq_len(D)) {
    diff_d <- x_mean[u_init, d] - x_mean[v_init, d]
    d2_x <- d2_x + diff_d * diff_d
  }
  ward_wt <- (mass[u_init] * mass[v_init]) / (mass[u_init] + mass[v_init])
  init_deltas <- ward_wt * (rho * d2_c + (1.0 - rho) * d2_x)

  # --- 6. Initialize binary min-heap (sorted insert via Floyd heapify) ---
  heap_cap <- max(1024L, 4L * n_init_edges)
  heap_val <- numeric(heap_cap)
  heap_a <- integer(heap_cap)
  heap_b <- integer(heap_cap)

  heap_size <- n_init_edges
  heap_val[seq_len(heap_size)] <- init_deltas
  heap_a[seq_len(heap_size)] <- u_init
  heap_b[seq_len(heap_size)] <- v_init

  # O(E) bottom-up heapify
  if (heap_size > 1L) {
    for (start_pos in seq.int(floor(heap_size / 2L), 1L, by = -1L)) {
      pos <- start_pos
      val_p <- heap_val[pos]
      a_p <- heap_a[pos]
      b_p <- heap_b[pos]
      repeat {
        left <- 2L * pos
        if (left > heap_size) break
        right <- left + 1L
        best <- left
        if (right <= heap_size) {
          vr <- heap_val[right]
          vl <- heap_val[left]
          if (vr < vl || (vr == vl && (heap_a[right] < heap_a[left] ||
             (heap_a[right] == heap_a[left] && heap_b[right] < heap_b[left])))) {
            best <- right
          }
        }
        vb <- heap_val[best]
        if (vb < val_p || (vb == val_p && (heap_a[best] < a_p ||
           (heap_a[best] == a_p && heap_b[best] < b_p)))) {
          heap_val[pos] <- vb
          heap_a[pos] <- heap_a[best]
          heap_b[pos] <- heap_b[best]
          pos <- best
        } else {
          break
        }
      }
      heap_val[pos] <- val_p
      heap_a[pos] <- a_p
      heap_b[pos] <- b_p
    }
  }

  # --- 7. Main contiguity-constrained agglomerative merge loop ---
  max_merges <- N0 - min_clusters
  hist_a <- integer(max_merges)
  hist_b <- integer(max_merges)
  hist_new <- integer(max_merges)
  hist_h <- numeric(max_merges)
  hist_n_after <- integer(max_merges)

  n_current <- N0
  step <- 0L
  exhausted <- FALSE

  while (n_current > min_clusters) {
    # Pop minimum valid (active, active) pair with lazy deletion
    found <- FALSE
    best_a <- 0L
    best_b <- 0L
    best_val <- 0.0

    while (heap_size > 0L) {
      ca <- heap_a[1L]
      cb <- heap_b[1L]
      cv <- heap_val[1L]

      # Move last element to root and sift down
      val_p <- heap_val[heap_size]
      a_p <- heap_a[heap_size]
      b_p <- heap_b[heap_size]
      heap_size <- heap_size - 1L

      if (heap_size > 0L) {
        pos <- 1L
        repeat {
          left <- 2L * pos
          if (left > heap_size) break
          right <- left + 1L
          best <- left
          if (right <= heap_size) {
            vr <- heap_val[right]
            vl <- heap_val[left]
            if (vr < vl || (vr == vl && (heap_a[right] < heap_a[left] ||
               (heap_a[right] == heap_a[left] && heap_b[right] < heap_b[left])))) {
              best <- right
            }
          }
          vb <- heap_val[best]
          if (vb < val_p || (vb == val_p && (heap_a[best] < a_p ||
             (heap_a[best] == a_p && heap_b[best] < b_p)))) {
            heap_val[pos] <- vb
            heap_a[pos] <- heap_a[best]
            heap_b[pos] <- heap_b[best]
            pos <- best
          } else {
            break
          }
        }
        heap_val[pos] <- val_p
        heap_a[pos] <- a_p
        heap_b[pos] <- b_p
      }

      if (active[ca] && active[cb]) {
        best_a <- ca
        best_b <- cb
        best_val <- cv
        found <- TRUE
        break
      }
    }

    if (!found) {
      exhausted <- TRUE
      break
    }

    # Merge best_a and best_b into new_id
    step <- step + 1L
    new_id <- N0 + step
    n_current <- n_current - 1L

    active[best_a] <- FALSE
    active[best_b] <- FALSE
    active[new_id] <- TRUE

    ma <- mass[best_a]
    mb <- mass[best_b]
    m_new <- ma + mb
    mass[new_id] <- m_new

    c_new <- (ma * c_mean[best_a, ] + mb * c_mean[best_b, ]) / m_new
    x_new <- (ma * x_mean[best_a, ] + mb * x_mean[best_b, ]) / m_new
    c_mean[new_id, ] <- c_new
    x_mean[new_id, ] <- x_new

    hist_a[step] <- best_a
    hist_b[step] <- best_b
    hist_new[step] <- new_id
    hist_h[step] <- best_val
    hist_n_after[step] <- n_current

    # Union live neighbors of best_a and best_b
    raw_nbrs <- c(adj[[best_a]], adj[[best_b]])
    adj[best_a] <- list(NULL)
    adj[best_b] <- list(NULL)

    if (length(raw_nbrs) > 0L) {
      live_nbrs <- unique(raw_nbrs[active[raw_nbrs]])
    } else {
      live_nbrs <- integer(0)
    }

    adj[[new_id]] <- live_nbrs
    n_nbrs <- length(live_nbrs)

    if (n_nbrs > 0L) {
      # Vectorized Delta(C_new, C_nb) for all live neighbors
      m_nb <- mass[live_nbrs]
      d2_c <- (c_mean[live_nbrs, 1L] - c_new[1L])^2 +
              (c_mean[live_nbrs, 2L] - c_new[2L])^2
      d2_x <- numeric(n_nbrs)
      for (d in seq_len(D)) {
        diff_d <- x_mean[live_nbrs, d] - x_new[d]
        d2_x <- d2_x + diff_d * diff_d
      }
      deltas <- ((m_new * m_nb) / (m_new + m_nb)) * (rho * d2_c + (1.0 - rho) * d2_x)

      # Ensure heap capacity before pushing n_nbrs new candidate pairs
      if (heap_size + n_nbrs > heap_cap) {
        new_cap <- max(heap_cap * 2L, heap_size + n_nbrs + 1024L)
        length(heap_val) <- new_cap
        length(heap_a) <- new_cap
        length(heap_b) <- new_cap
        heap_cap <- new_cap
      }

      for (idx in seq_len(n_nbrs)) {
        nb <- live_nbrs[idx]
        adj[[nb]] <- c(adj[[nb]], new_id)

        # Store canonical pair (a < b); since new_id > all previous IDs, nb < new_id
        val_p <- deltas[idx]
        a_p <- nb
        b_p <- new_id

        heap_size <- heap_size + 1L
        pos <- heap_size
        while (pos > 1L) {
          parent <- floor(pos / 2L)
          vp <- heap_val[parent]
          if (val_p < vp || (val_p == vp && (a_p < heap_a[parent] ||
             (a_p == heap_a[parent] && b_p < heap_b[parent])))) {
            heap_val[pos] <- vp
            heap_a[pos] <- heap_a[parent]
            heap_b[pos] <- heap_b[parent]
            pos <- parent
          } else {
            break
          }
        }
        heap_val[pos] <- val_p
        heap_a[pos] <- a_p
        heap_b[pos] <- b_p
      }
    }
  }

  merge_history <- if (step > 0L) {
    data.frame(
      step = seq_len(step),
      cluster_a = hist_a[seq_len(step)],
      cluster_b = hist_b[seq_len(step)],
      new_cluster = hist_new[seq_len(step)],
      height = hist_h[seq_len(step)],
      n_clusters_after = hist_n_after[seq_len(step)]
    )
  } else {
    data.frame(
      step = integer(0),
      cluster_a = integer(0),
      cluster_b = integer(0),
      new_cluster = integer(0),
      height = numeric(0),
      n_clusters_after = integer(0)
    )
  }

  return(structure(
    list(
      N0 = N0,
      K0_reached = n_current,
      min_clusters_target = min_clusters,
      exhausted_adjacencies = exhausted,
      rho = rho,
      connectivity = connectivity,
      merge_history = merge_history
    ),
    class = "support_merge_tree"
  ))
}


#' Cut a Contiguity-Constrained Merge Tree at Target Cluster Count M (or kappa%)
#'
#' Applies the first `N0 - M` merges in `merge_tree` and aggregates atomic
#' supports additively via a single sparse matrix product W_final = Z %*% W_0.
#'
#' @param merge_tree Output of `build_merge_tree()`.
#' @param atomic_res Original atomic support list passed to `build_merge_tree()`.
#' @param M Desired number of final clusters (integer). Overrides `kappa` if both given.
#' @param kappa Desired number of clusters expressed as a percentage in `(0, 100]`
#'   of N_0 (e.g., `kappa = 50` targets `round(0.5 * N0)` clusters).
#' @param cov_raster Optional `terra::SpatRaster`, required only if `rebuild_geoms = TRUE`
#'   for `region_growing` (whose atomic output has `geoms = NULL` unless polygonized).
#' @param rebuild_geoms Logical; if `TRUE`, builds merged `sf` polygons for Voronoi
#'   (via `st_union`) or Region Growing (via `terra::as.polygons`). Always `NULL`
#'   for Graph Diffusion (soft probabilistic support).
#'
#' @return Named list `(data, W, seeds, geoms, atomic_map, meta)`.
cut_merge_tree <- function(
    merge_tree,
    atomic_res,
    M = NULL,
    kappa = NULL,
    cov_raster = NULL,
    rebuild_geoms = FALSE
) {
  if (!inherits(merge_tree, "support_merge_tree")) {
    stop("merge_tree must be an object produced by build_merge_tree().")
  }

  N0 <- merge_tree$N0
  hist_df <- merge_tree$merge_history
  n_available <- nrow(hist_df)

  if (is.null(M) && is.null(kappa)) {
    stop("Either M or kappa must be specified.")
  }

  if (is.null(M)) {
    if (!is.numeric(kappa) || length(kappa) != 1L || kappa <= 0 || kappa > 100) {
      stop("kappa must be a numeric scalar in (0, 100].")
    }
    M_target <- max(1L, as.integer(round(N0 * (kappa / 100.0))))
  } else {
    M_target <- max(1L, as.integer(round(M)))
  }

  if (M_target < merge_tree$K0_reached && !merge_tree$exhausted_adjacencies) {
    stop(sprintf(
      "Requested M = %d is smaller than merge_tree$K0_reached = %d; rebuild tree with smaller min_clusters.",
      M_target, merge_tree$K0_reached
    ))
  }

  n_apply <- max(0L, min(n_available, N0 - M_target))
  M_achieved <- N0 - n_apply
  stopped_early <- (M_achieved > M_target)

  # --- 1. Resolve atomic -> final cluster mapping via merge forest ---
  if (n_apply == 0L) {
    atomic_to_final <- seq_len(N0)
  } else {
    parent <- seq_len(N0 + n_apply)
    ca_vec <- hist_df$cluster_a[seq_len(n_apply)]
    cb_vec <- hist_df$cluster_b[seq_len(n_apply)]
    nid_vec <- hist_df$new_cluster[seq_len(n_apply)]

    for (s in seq_len(n_apply)) {
      parent[ca_vec[s]] <- nid_vec[s]
      parent[cb_vec[s]] <- nid_vec[s]
    }

    roots <- integer(N0)
    for (k in seq_len(N0)) {
      curr <- k
      while (parent[curr] != curr) {
        curr <- parent[curr]
      }
      roots[k] <- curr
    }

    # Deterministic relabeling 1..M_achieved ordered by first appearance of each root
    unique_roots <- unique(roots)
    atomic_to_final <- match(roots, unique_roots)
  }

  final_site_names <- as.character(seq_len(M_achieved))

  # --- 2. Additive support aggregation: W_final = Z %*% W_0 ---
  Z <- Matrix::sparseMatrix(
    i = atomic_to_final,
    j = seq_len(N0),
    x = rep(1.0, N0),
    dims = c(M_achieved, N0)
  )
  W_final <- methods::as(Z %*% atomic_res$W, "dgCMatrix")
  W_final <- Matrix::drop0(W_final)
  rownames(W_final) <- final_site_names

  # Guard against tiny numerical overshoot (> 1) after sparse summation
  if (length(W_final@x) > 0L) {
    W_final@x <- pmin(W_final@x, 1.0)
  }

  # --- 3. Point union: remap checklists to merged site IDs ---
  merged_data <- atomic_res$data
  atomic_idx <- match(as.character(merged_data$site), as.character(atomic_res$seeds$site))
  if (anyNA(atomic_idx)) {
    stop("[agglomerative_merge] Failed to match observation atomic site IDs to atomic_res$seeds.")
  }
  merged_data$atomic_site <- as.character(merged_data$site)
  merged_data$site <- as.character(atomic_to_final[atomic_idx])

  # --- 4. Optional geometry union / polygonization ---
  geoms_sf <- NULL
  if (isTRUE(rebuild_geoms)) {
    if (!is.null(atomic_res$geoms)) {
      g_df <- atomic_res$geoms
      g_idx <- match(as.character(g_df$site), as.character(atomic_res$seeds$site))
      g_df$site <- as.character(atomic_to_final[g_idx])

      target_crs <- sf::st_crs(g_df)
      merged_geom_list <- vector("list", M_achieved)

      for (m_idx in seq_len(M_achieved)) {
        s_name <- final_site_names[m_idx]
        sub_g <- sf::st_geometry(g_df)[g_df$site == s_name]
        if (length(sub_g) == 1L) {
          merged_geom_list[[m_idx]] <- sub_g[[1]]
        } else {
          # Close microscopic floating-point slivers from independent tile-disc intersections
          u_g <- sf::st_buffer(
            sf::st_union(sf::st_buffer(sub_g, dist = 0.05, joinStyle = "MITRE", mitreLimit = 2)),
            dist = -0.05,
            joinStyle = "MITRE",
            mitreLimit = 2
          )
          if (length(u_g) > 0L && inherits(u_g[[1]], "GEOMETRYCOLLECTION")) {
            u_g <- sf::st_union(sf::st_collection_extract(u_g, "POLYGON"))
          }
          if (length(u_g) == 0L || sf::st_is_empty(u_g[[1]])) {
            u_g <- sf::st_union(sub_g)
          }
          merged_geom_list[[m_idx]] <- u_g[[1]]
        }
      }

      geoms_sf <- sf::st_sf(
        site = final_site_names,
        geometry = sf::st_make_valid(sf::st_sfc(merged_geom_list, crs = target_crs))
      )
    } else if (identical(atomic_res$meta$method, "region_growing")) {
      if (is.null(cov_raster)) {
        warning("[agglomerative_merge] cov_raster is required to polygonize region_growing supports; returning geoms = NULL.")
      } else {
        trip <- Matrix::summary(W_final)
        r_tmp <- terra::rast(cov_raster[[1]])
        terra::values(r_tmp) <- NA_integer_
        r_tmp[trip$j] <- trip$i
        polys <- terra::as.polygons(r_tmp, dissolve = TRUE)
        geoms_sf <- sf::st_as_sf(polys)
        colnames(geoms_sf)[1] <- "site"
        geoms_sf$site <- as.character(geoms_sf$site)
        sf::st_crs(geoms_sf) <- terra::crs(cov_raster)
        geoms_sf <- geoms_sf[match(final_site_names, geoms_sf$site), ]
      }
    }
  }

  atomic_map <- data.frame(
    atomic_site = as.character(atomic_res$seeds$site),
    cell_id = atomic_res$seeds$cell_id,
    site = as.character(atomic_to_final),
    stringsAsFactors = FALSE
  )

  meta <- atomic_res$meta
  meta$merge <- list(
    rho = merge_tree$rho,
    M_requested = M_target,
    kappa_requested = kappa,
    M_achieved = M_achieved,
    N0 = N0,
    n_merges_applied = n_apply,
    stopped_early = stopped_early,
    connectivity = merge_tree$connectivity
  )

  return(list(
    data = merged_data,
    W = W_final,
    seeds = atomic_res$seeds,
    geoms = geoms_sf,
    atomic_map = atomic_map,
    meta = meta
  ))
}


#' Contiguity-Constrained Agglomerative Merging (One-Call Wrapper)
#'
#' Runs bottom-up contiguity-constrained merging on an atomic support object
#' until `M` clusters (or `kappa`% of N_0) remain, or until no spatially adjacent
#' pairs exist.
#'
#' @param atomic_res Output list `(data, W, seeds, geoms, meta)` from an atomic
#'   support estimator.
#' @param cov_raster Projected, standardized `terra::SpatRaster`.
#' @param M Target number of final clusters (integer). Overrides `kappa` if provided.
#' @param kappa Target cluster count as percentage in `(0, 100]` of N_0.
#' @param rho Convex weight in `[0, 1]` on geographic compactness vs. covariate homogeneity.
#' @param state_covs Covariate layer names.
#' @param connectivity Grid connectivity (`4L` or `8L`, defaults to `atomic_res$meta$connectivity`).
#' @param coord_scale `"zscore"` or `"isotropic"`.
#' @param standardize_covs Logical; set `TRUE` only if `cov_raster` is unstandardized.
#' @param rebuild_geoms Logical; if `TRUE`, builds merged `sf` polygons where applicable.
#' @param return_tree Logical; if `TRUE`, attaches the `support_merge_tree` as `$tree`.
#'
#' @return Named list `(data, W, seeds, geoms, atomic_map, meta)` (plus `tree` if requested).
agglomerative_merge <- function(
    atomic_res,
    cov_raster,
    M = NULL,
    kappa = NULL,
    rho = 0.5,
    state_covs = names(cov_raster),
    connectivity = NULL,
    coord_scale = c("zscore", "isotropic"),
    standardize_covs = FALSE,
    rebuild_geoms = FALSE,
    return_tree = FALSE
) {
  N0 <- nrow(atomic_res$W)

  if (is.null(M) && is.null(kappa)) {
    stop("Either M or kappa must be specified.")
  }

  M_target <- if (!is.null(M)) {
    max(1L, as.integer(round(M)))
  } else {
    if (!is.numeric(kappa) || length(kappa) != 1L || kappa <= 0 || kappa > 100) {
      stop("kappa must be a numeric scalar in (0, 100].")
    }
    max(1L, as.integer(round(N0 * (kappa / 100.0))))
  }

  tree <- build_merge_tree(
    atomic_res = atomic_res,
    cov_raster = cov_raster,
    rho = rho,
    state_covs = state_covs,
    min_clusters = M_target,
    connectivity = connectivity,
    coord_scale = coord_scale,
    standardize_covs = standardize_covs
  )

  res <- cut_merge_tree(
    merge_tree = tree,
    atomic_res = atomic_res,
    M = M_target,
    kappa = kappa,
    cov_raster = cov_raster,
    rebuild_geoms = rebuild_geoms
  )

  if (isTRUE(return_tree)) {
    res$tree <- tree
  }

  return(res)
}


#' Verify All Four Physical Support Constraints (Lemma 1)
#'
#' Checks (1) Mutually Exclusive Support, (2) Bounded Reach, (3) Point Inclusion,
#' and (4) Contiguity on any atomic or merged spatial support object.
#'
#' @param support_res Output list from an atomic estimator or `agglomerative_merge()`.
#' @param cov_raster Projected `terra::SpatRaster`.
#' @param R_max Optional reach bound in meters (defaults to `support_res$meta$params$R_max`).
#' @param connectivity Optional grid connectivity (defaults to `support_res$meta$connectivity` or `8L`).
#' @param tol Numerical tolerance for weight bounds.
#'
#' @return Named list of logical flags and diagnostic summaries.
verify_support_constraints <- function(
    support_res,
    cov_raster,
    R_max = NULL,
    connectivity = NULL,
    tol = 1e-6
) {
  W <- Matrix::drop0(methods::as(support_res$W, "dgCMatrix"))
  df <- support_res$data

  if (is.null(R_max) && !is.null(support_res$meta$params$R_max)) {
    R_max <- support_res$meta$params$R_max
  }
  if (is.null(connectivity)) {
    connectivity <- if (!is.null(support_res$meta$connectivity)) {
      as.integer(support_res$meta$connectivity)
    } else {
      8L
    }
  }

  # 1. Mutually Exclusive Support: w_ij in [0, 1] and sum_i w_ij <= 1
  max_col_sum <- if (length(W@x) > 0L) max(Matrix::colSums(W)) else 0.0
  min_w <- if (length(W@x) > 0L) min(W@x) else 0.0
  max_w <- if (length(W@x) > 0L) max(W@x) else 0.0
  mutually_exclusive <- (min_w >= -tol) && (max_w <= 1.0 + tol) && (max_col_sum <= 1.0 + tol)

  # 2. Point Inclusion: every cluster non-empty and w_{i, cell(s_n)} > 0
  site_names <- rownames(W)
  row_idx <- match(as.character(df$site), site_names)
  non_empty_all <- all(seq_len(nrow(W)) %in% row_idx)
  pt_weights <- W[cbind(row_idx, as.integer(df$cell_id))]
  point_inclusion <- non_empty_all && all(!is.na(row_idx)) && all(pt_weights > 0)

  # 3. Bounded Reach
  max_violation_dist <- NA_real_
  bounded_reach <- NA
  if (!is.null(R_max)) {
    r_res <- terra::res(cov_raster)
    # Voronoi clips continuous cells, so cell centroid may exceed R_max by up to half cell diagonal
    reach_pad <- if (identical(support_res$meta$method, "voronoi_tessellations")) {
      0.5 * sqrt(r_res[1]^2 + r_res[2]^2) + tol
    } else {
      tol
    }

    trip <- Matrix::summary(W)
    trip <- trip[trip$x > 0, , drop = FALSE]
    all_cells <- unique(c(trip$j, as.integer(df$cell_id)))
    xy_lut <- terra::xyFromCell(cov_raster, all_cells)

    cell_to_lut <- integer(terra::ncell(cov_raster))
    cell_to_lut[all_cells] <- seq_len(length(all_cells))

    # For Voronoi, measure distance to seed coordinates; for grid methods, to seed cell centroids
    seed_by_site <- split(unique(as.integer(df$cell_id)), row_idx[!duplicated(cbind(row_idx, df$cell_id))])
    cells_by_site <- split(trip$j, trip$i)

    max_dist_excess <- -Inf
    for (s_nm in names(cells_by_site)) {
      s_cells <- cells_by_site[[s_nm]]
      p_cells <- seed_by_site[[s_nm]]

      c_xy <- xy_lut[cell_to_lut[s_cells], , drop = FALSE]
 
      if (identical(support_res$meta$method, "voronoi_tessellations") && !is.null(support_res$seeds)) {
        s_idx <- match(p_cells, support_res$seeds$cell_id)
        p_xy <- as.matrix(support_res$seeds[s_idx, c("x", "y"), drop = FALSE])
      } else {
        p_xy <- xy_lut[cell_to_lut[p_cells], , drop = FALSE]
      }

      # Distance from each support cell to nearest assigned seed cell in same cluster
      min_d <- rep(Inf, nrow(c_xy))
      for (k in seq_len(nrow(p_xy))) {
        dk <- sqrt((c_xy[, 1] - p_xy[k, 1])^2 + (c_xy[, 2] - p_xy[k, 2])^2)
        min_d <- pmin(min_d, dk)
      }
      max_dist_excess <- max(max_dist_excess, max(min_d) - (R_max + reach_pad))
    }
    max_violation_dist <- max(0.0, max_dist_excess)
    bounded_reach <- (max_dist_excess <= 0.0)
  }

  # 4. Contiguity: each cluster's positive-support cells form a single connected component
  trip <- Matrix::summary(W)
  trip <- trip[trip$x > 0, , drop = FALSE]
  cells_by_site <- split(trip$j, trip$i)

  n_disconnected <- 0L
  for (s_nm in names(cells_by_site)) {
    s_cells <- sort(unique(cells_by_site[[s_nm]]))
    if (length(s_cells) <= 1L) next
    adj_sub <- .am_build_cell_adjacency(cov_raster, s_cells, connectivity = connectivity)
    g_sub <- igraph::make_empty_graph(n = length(s_cells), directed = FALSE)
    if (length(adj_sub$edge_u) > 0L) {
      g_sub <- igraph::add_edges(g_sub, as.vector(rbind(adj_sub$edge_u, adj_sub$edge_v)))
    }
    if (igraph::components(g_sub)$no > 1L) {
      n_disconnected <- n_disconnected + 1L
    }
  }
  contiguity <- (n_disconnected == 0L)

  all_pass <- isTRUE(mutually_exclusive) &&
    isTRUE(point_inclusion) &&
    (is.na(bounded_reach) || isTRUE(bounded_reach)) &&
    isTRUE(contiguity)

  return(list(
    all_pass = all_pass,
    mutually_exclusive = mutually_exclusive,
    max_col_sum = max_col_sum,
    point_inclusion = point_inclusion,
    bounded_reach = bounded_reach,
    max_reach_excess_m = max_violation_dist,
    contiguity = contiguity,
    n_disconnected_clusters = n_disconnected
  ))
}