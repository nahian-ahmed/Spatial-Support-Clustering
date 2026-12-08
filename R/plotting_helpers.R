####################
# Plotting helpers
####################

library(ggplot2)
library(terra)
library(sf)
library(dplyr)
library(ggforce)
library(patchwork)
library(ggnewscale)
library(Matrix)


plot_sites <- function(
    base_train_df,
    all_clusterings,
    all_site_geometries,
    elevation_raster, # INPUT IS ALBERS (res_m)
    methods_to_plot,
    boundary_shp_path,
    output_path,
    zoom_box = list(
        longitude = c(-123.025, -122.992),
        latitude = c(44.085, 44.118)
    ),
    cluster_labels = FALSE,
    all_w_matrices = NULL,
    ncol = 6L,
    width = 14,
    height = 6
) {
    # --- 0. Setup Coordinate Systems ---
    albers_crs_str <- terra::crs(elevation_raster)
    wgs84_crs_sf <- sf::st_crs(4326)
    wgs84_crs_str <- "EPSG:4326"
    r_res <- terra::res(elevation_raster)

    # --- 1. Prepare Rasters ---
    valid_boundary <- terra::vect(boundary_shp_path)
    valid_boundary_albers <- terra::project(valid_boundary, albers_crs_str)

    region_albers <- terra::crop(elevation_raster[[1]], valid_boundary_albers, mask = TRUE)
    base_rast_df_albers <- as.data.frame(region_albers, xy = TRUE)
    elev_col_name <- names(base_rast_df_albers)[3]

    base_rast_min <- min(base_rast_df_albers[[elev_col_name]], na.rm = TRUE)
    base_rast_max <- max(base_rast_df_albers[[elev_col_name]], na.rm = TRUE)

    # Prepare WGS84 Raster
    region_wgs84 <- terra::project(region_albers, wgs84_crs_str)
    base_rast_df_wgs84 <- as.data.frame(region_wgs84, xy = TRUE)
    bbox_full <- terra::ext(region_wgs84)

    # --- 2. Create Left Plot (Observations in WGS84) ---
    obs_plot <- ggplot() +
        geom_raster(
            data = base_rast_df_wgs84,
            aes(x = x, y = y, fill = .data[[elev_col_name]]),
            show.legend = TRUE
        ) +
        scale_fill_viridis_c(
            option = "H",
            limits = c(base_rast_min, base_rast_max),
            name = "Elevation (m)"
        ) +
        geom_point(
            data = base_train_df,
            aes(x = longitude, y = latitude),
            color = "black", size = 1, shape = 21, fill = "#FBFAF5",
            show.legend = FALSE
        ) +
        annotate(
            "segment",
            x = -123.85, xend = zoom_box$longitude[1],
            y = 44.425, yend = (zoom_box$latitude[1] + zoom_box$latitude[2]) / 2,
            colour = "yellow"
        ) +
        annotate(
            "label",
            x = -124.05, y = 44.425,
            label = "Zoomed-in region",
            size = 3.25
        ) +
        geom_rect(
            aes(
                xmin = zoom_box$longitude[1], xmax = zoom_box$longitude[2],
                ymin = zoom_box$latitude[1], ymax = zoom_box$latitude[2]
            ),
            fill = "red", color = "red", alpha = 0.1, show.legend = FALSE
        ) +
        labs(
            title = "Species Observations",
            x = "Longitude",
            y = "Latitude"
        ) +
        theme_bw() +
        coord_fixed(
            ratio = 1.0,
            xlim = c(bbox_full$xmin, bbox_full$xmax),
            ylim = c(bbox_full$ymin, bbox_full$ymax),
            expand = FALSE
        ) +
        theme(
            plot.title = element_text(
                size = 12, hjust = 0.5, face = "bold",
                vjust = -1.5, margin = margin(b = -10)
            ),
            legend.position = "bottom",
            legend.direction = "horizontal",
            legend.margin = margin(t = -50),
            legend.title = element_text(size = 10, vjust = 1),
            legend.text = element_text(size = 8)
        )

    # --- 3. Create Right Plots (Zoomed Clusters in ALBERS) ---
    zoom_poly_wgs84 <- sf::st_as_sfc(sf::st_bbox(c(
        xmin = zoom_box$longitude[1], xmax = zoom_box$longitude[2],
        ymin = zoom_box$latitude[1], ymax = zoom_box$latitude[2]
    ), crs = wgs84_crs_sf))

    zoom_poly_albers <- sf::st_transform(zoom_poly_wgs84, albers_crs_str)
    zoom_bbox_albers <- sf::st_bbox(zoom_poly_albers)

    # Identify raster cells inside zoom box once (for soft-support tile rendering)
    zoom_ext <- terra::ext(
        zoom_bbox_albers["xmin"], zoom_bbox_albers["xmax"],
        zoom_bbox_albers["ymin"], zoom_bbox_albers["ymax"]
    )
    zoom_cells <- terra::cells(elevation_raster[[1]], zoom_ext)

    zoom_plots <- list()

    for (method_name in methods_to_plot) {

        # A. Prepare Points
        if (!method_name %in% names(all_clusterings)) next
        pts_df <- all_clusterings[[method_name]]
        if (is.list(pts_df) && "result_df" %in% names(pts_df)) pts_df <- pts_df$result_df
        if (is.list(pts_df) && "data" %in% names(pts_df)) pts_df <- pts_df$data
        if (is.null(pts_df)) next

        pts_sf <- sf::st_as_sf(pts_df, coords = c("longitude", "latitude"), crs = wgs84_crs_sf)
        pts_sf_albers <- sf::st_transform(pts_sf, albers_crs_str)
        pts_coords <- sf::st_coordinates(pts_sf_albers)

        pts_df_albers <- pts_df
        pts_df_albers$x <- pts_coords[, 1]
        pts_df_albers$y <- pts_coords[, 2]
        pts_df_albers$site <- as.factor(as.character(pts_df_albers$site))

        pts_df_zoom <- pts_df_albers[
            (pts_df_albers$x > zoom_bbox_albers["xmin"]) &
            (pts_df_albers$x < zoom_bbox_albers["xmax"]) &
            (pts_df_albers$y > zoom_bbox_albers["ymin"]) &
            (pts_df_albers$y < zoom_bbox_albers["ymax"]),
        ]

        # B. Prepare Labels (Deduped)
        pts_labels <- data.frame()
        if (cluster_labels && nrow(pts_df_zoom) > 0) {
            visible_sites <- levels(droplevels(pts_df_zoom$site))
            site_map <- seq_along(visible_sites)
            names(site_map) <- visible_sites
            pts_df_zoom$plot_label <- site_map[as.character(pts_df_zoom$site)]
            pts_labels <- pts_df_zoom[!duplicated(pts_df_zoom[, c("x", "y")]), ]
        }

        # C. Prepare Polygons (crisp support) OR Soft Support Tiles (e.g., graphDiffusion)
        has_polys <- FALSE
        has_soft_tiles <- FALSE
        geom_sf_zoom <- NULL
        soft_tiles_df <- NULL
        soft_outline_sf <- NULL

        if (!is.null(all_site_geometries) && method_name %in% names(all_site_geometries)) {
            geom_sf <- all_site_geometries[[method_name]]
            if (!is.null(geom_sf)) {
                if (is.na(sf::st_crs(geom_sf))) sf::st_crs(geom_sf) <- albers_crs_str
                geom_sf$site <- as.factor(as.character(geom_sf$site))
                geom_sf_zoom <- suppressWarnings(sf::st_crop(geom_sf, zoom_bbox_albers))

                if (nrow(geom_sf_zoom) > 0) {
                    if (any(grepl("COLLECTION", sf::st_geometry_type(geom_sf_zoom)))) {
                        geom_sf_zoom <- sf::st_collection_extract(geom_sf_zoom, "POLYGON")
                    }
                    if (nrow(geom_sf_zoom) > 0) has_polys <- TRUE
                }
            }
        }

        if (!has_polys && !is.null(all_w_matrices) && method_name %in% names(all_w_matrices)) {
            w_mat <- all_w_matrices[[method_name]]
            if (!is.null(w_mat) && length(zoom_cells) > 0L) {
                w_sub <- w_mat[, zoom_cells, drop = FALSE]
                trip <- Matrix::summary(w_sub)
                trip <- trip[trip$x > 0, , drop = FALSE]

                if (nrow(trip) > 0L) {
                    site_names_w <- if (!is.null(rownames(w_mat))) rownames(w_mat) else as.character(seq_len(nrow(w_mat)))
                    pt_cells_all <- terra::cellFromXY(elevation_raster[[1]], pts_coords)
                    pt_sites_all <- as.character(pts_df_albers$site)

                    zoom_rc_all <- terra::rowColFromCell(elevation_raster[[1]], zoom_cells)
                    z_rmin <- min(zoom_rc_all[, 1]); z_rmax <- max(zoom_rc_all[, 1])
                    z_cmin <- min(zoom_rc_all[, 2]); z_cmax <- max(zoom_rc_all[, 2])

                    # Pick dominant cluster per cell
                    o <- order(trip$j, -trip$x)
                    trip_top <- trip[o, , drop = FALSE]
                    trip_top <- trip_top[!duplicated(trip_top$j), , drop = FALSE]

                    top_global <- zoom_cells[trip_top$j]
                    top_rc <- terra::rowColFromCell(elevation_raster[[1]], top_global)
                    top_sites <- site_names_w[trip_top$i]

                    # Strictly drop detached argmax islands (no reassignment)
                    keep_mask <- rep(TRUE, nrow(trip_top))
                    for (s_val in unique(top_sites)) {
                        idx <- which(top_sites == s_val)
                        seed_cells_s <- pt_cells_all[pt_sites_all == s_val]

                        if (length(idx) == 1L) {
                            has_seed <- top_global[idx] %in% seed_cells_s
                            touches_edge <- (top_rc[idx, 1] %in% c(z_rmin, z_rmax)) ||
                                            (top_rc[idx, 2] %in% c(z_cmin, z_cmax))
                            if (!has_seed && !touches_edge) keep_mask[idx] <- FALSE
                            next
                        }

                        # 4-connected components match visual polygon borders
                        d_manh <- as.matrix(stats::dist(top_rc[idx, , drop = FALSE], method = "manhattan"))
                        adj_pairs <- which(d_manh == 1 & upper.tri(d_manh), arr.ind = TRUE)
                        g_comp <- igraph::make_empty_graph(n = length(idx), directed = FALSE)
                        if (nrow(adj_pairs) > 0L) {
                            g_comp <- igraph::add_edges(g_comp, as.vector(t(adj_pairs)))
                        }
                        comp_mem <- igraph::components(g_comp)$membership

                        for (cid in unique(comp_mem)) {
                            c_idx <- idx[comp_mem == cid]
                            has_seed <- any(top_global[c_idx] %in% seed_cells_s)
                            touches_edge <- any(
                                top_rc[c_idx, 1] == z_rmin | top_rc[c_idx, 1] == z_rmax |
                                top_rc[c_idx, 2] == z_cmin | top_rc[c_idx, 2] == z_cmax
                            )
                            if (!has_seed && !touches_edge) {
                                keep_mask[c_idx] <- FALSE
                            }
                        }
                    }

                    trip_top <- trip_top[keep_mask, , drop = FALSE]
                    if (nrow(trip_top) == 0L) next

                    global_cells <- zoom_cells[trip_top$j]
                    xy_cells <- terra::xyFromCell(elevation_raster[[1]], global_cells)
                    site_labels <- site_names_w[trip_top$i]

                    max_w <- max(trip_top$x)
                    norm_w <- if (max_w > 0) trip_top$x / max_w else rep(0.5, nrow(trip_top))

                    # Power stretch maps 3 orders of magnitude cleanly across [0.35, 0.95]
                    scaled_w <- pmin(1.0, norm_w)^0.25

                    soft_tiles_df <- data.frame(
                        x = xy_cells[, 1],
                        y = xy_cells[, 2],
                        site = factor(site_labels, levels = levels(pts_df_albers$site)),
                        tile_alpha = 0.25 + 0.70 * scaled_w
                    )
                    has_soft_tiles <- TRUE

                    # Dissolve dominant-cluster cells inside zoom box into cluster outlines
                    r_dom <- terra::crop(elevation_raster[[1]], zoom_ext, snap = "out")
                    terra::values(r_dom) <- NA_integer_
                    dom_cells <- terra::cellFromXY(r_dom, xy_cells)
                    valid_dom <- !is.na(dom_cells)
                    r_dom[dom_cells[valid_dom]] <- trip_top$i[valid_dom]

                    dom_polys <- terra::as.polygons(r_dom, dissolve = TRUE)
                    if (length(dom_polys) > 0L) {
                        soft_outline_sf <- sf::st_as_sf(dom_polys)
                        sf::st_crs(soft_outline_sf) <- albers_crs_str
                    }

                    
                }
            }
        }

        # D. Construct Plot
        p_zoom <- ggplot() +
            geom_raster(
                data = base_rast_df_albers,
                aes(x = x, y = y, fill = .data[[elev_col_name]]),
                show.legend = FALSE
            ) +
            scale_fill_viridis_c(
                option = "H",
                limits = c(base_rast_min, base_rast_max),
                aesthetics = "fill"
            ) +
            new_scale_fill()

        if (has_polys) {
            p_zoom <- p_zoom +
                geom_sf(
                    data = geom_sf_zoom,
                    aes(fill = site),
                    alpha = 0.6,
                    color = "black",
                    linewidth = 0.25,
                    show.legend = FALSE,
                    inherit.aes = FALSE
                )
        } else if (has_soft_tiles) {
            p_zoom <- p_zoom +
                geom_tile(
                    data = soft_tiles_df,
                    aes(x = x, y = y, fill = site, alpha = tile_alpha),
                    width = r_res[1],
                    height = r_res[2],
                    color = NA,
                    show.legend = FALSE,
                    inherit.aes = FALSE
                ) +
                scale_alpha_identity()

            if (!is.null(soft_outline_sf)) {
                p_zoom <- p_zoom +
                    geom_sf(
                        data = soft_outline_sf,
                        fill = NA,
                        color = "black",
                        linewidth = 0.25,
                        show.legend = FALSE,
                        inherit.aes = FALSE
                    )
            }
        }

        p_zoom <- p_zoom +
            geom_point(
                data = pts_df_zoom,
                aes(x = x, y = y, fill = site),
                shape = 21, size = 2.0,
                color = "black",
                show.legend = FALSE
            ) +
            {if (cluster_labels && nrow(pts_labels) > 0)
                geom_text(
                    data = pts_labels,
                    aes(x = x, y = y, label = plot_label),
                    hjust = 0.5, vjust = -0.5,
                    size = 2.5, fontface = "bold", color = "black",
                    inherit.aes = FALSE
                )
            } +
            scale_fill_discrete() +
            coord_sf(
                xlim = c(zoom_bbox_albers["xmin"], zoom_bbox_albers["xmax"]),
                ylim = c(zoom_bbox_albers["ymin"], zoom_bbox_albers["ymax"]),
                crs = albers_crs_str,
                expand = FALSE
            ) +
            theme_bw() +
            labs(title = method_name) +
            theme(
                axis.title = element_blank(), axis.text = element_blank(),
                axis.ticks = element_blank(), plot.title = element_text(size = 10, hjust = 0.5),
                panel.grid.major = element_blank(), panel.grid.minor = element_blank()
            )

        zoom_plots[[method_name]] <- p_zoom
    }

    # --- 4. Assemble the Final Plot ---
    n_cols_eff <- min(as.integer(ncol), max(1L, length(zoom_plots)))
    plot_clust <- patchwork::wrap_plots(zoom_plots, ncol = n_cols_eff, byrow = TRUE)
    final_plot <- obs_plot + plot_clust +
        plot_layout(nrow = 1, widths = c(1, 4))

    ggsave(output_path, plot = final_plot, width = width, height = height, dpi = 300)
    cat(sprintf("--- Site cluster plot saved to %s ---\n", output_path))
}