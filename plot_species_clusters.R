################################################################
# Plot Species Cluster-Based Experiments
# Baselines + Unified Spatial Support Methods
################################################################

library(dplyr)
library(ggplot2)
library(tidyr)
library(ggpubr)
library(patchwork)
library(FSA)      # For Dunn's Test
library(stringr)  # For string manipulation
library(terra)    # Loaded early to avoid masking issues
library(sf)
library(lme4)     # Mixed-effects models
library(sjPlot)   # Plotting estimates
library(scales)   # For squishing scale limits


# Create output directory
output_dir <- file.path("output", "species_experiments", "clusters")
output_plot_dir <- file.path(output_dir, "plots")
map_output_dir <- file.path(output_plot_dir, "maps")
if (!dir.exists(map_output_dir)) dir.create(map_output_dir, recursive = TRUE)

# -------------------------------------------------------------------------
# 1. Load Data & Define Palette / Order
# -------------------------------------------------------------------------
data <- read.delim(file.path(output_dir, "predictive_performance.csv"), sep = ",", header = TRUE)

species_map <- read.csv("./species_descr_ext.csv")

data <- data %>%
  left_join(species_map %>% select(Species, Abbreviation), by = c("species" = "Abbreviation")) %>%
  mutate(species = ifelse(!is.na(Species), Species, species)) %>%
  select(-Species)

# Manual color scale covering all baselines + unified spatial support methods
colors <- c(
  "lat-long"             = "navy",
  "1to10"                = "cyan",
  "2to10"                = "pink",
  "2to10-sameObs"        = "green",
  "1-kmSq"               = "orange",
  "rounded-4"            = "yellow",
  "DBSC"                 = "darkgrey",
  "clustGeo"             = "forestgreen",
  "voronoiTessellations" = "#7B3294",
  "regionGrowing"        = "#008080",
  "graphDiffusion"       = "#E7298A"
)

# Canonical algorithm display order (filtered dynamically to present methods)
base_alg_order <- c(
  "lat-long", "1-kmSq", "DBSC", "1to10", "2to10-sameObs",
  "2to10", "rounded-4", "clustGeo",
  "voronoiTessellations", "regionGrowing", "graphDiffusion"
)

# -------------------------------------------------------------------------
# (1) Prepare Final Datasets
# -------------------------------------------------------------------------
final_data_auc <- data %>%
  filter(!grepl("^clustGeo-", method))

final_data_auprc <- final_data_auc

active_alg_order <- intersect(base_alg_order, unique(final_data_auc$method))

# -------------------------------------------------------------------------
# (2) Plot Raw AUC and AUPRC
# -------------------------------------------------------------------------
plot_raw_performance <- function(df, metric_col, y_label, output_filename) {

  species_order <- df %>%
    group_by(species) %>%
    summarise(metric_mean = mean(.data[[metric_col]], na.rm = TRUE), .groups = "drop") %>%
    arrange(metric_mean) %>%
    pull(species)

  df$species <- factor(df$species, levels = species_order)

  alg_order <- intersect(base_alg_order, unique(df$method))
  df <- df %>% filter(method %in% alg_order)
  df$method <- factor(df$method, levels = alg_order)

  y_limits <- c(min(df[[metric_col]], na.rm = TRUE), max(df[[metric_col]], na.rm = TRUE))

  build_panel <- function(data_subset, show_y_title) {
    ggplot(data_subset, aes(x = species, y = .data[[metric_col]], fill = method)) +
      geom_boxplot(outlier.size = 0.5, lwd = 0.3) +
      theme_classic() +
      coord_flip() +
      scale_fill_manual(values = colors, drop = TRUE) +
      guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
      theme(
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 14),
        legend.position = "bottom",
        legend.title = element_blank()
      ) +
      labs(x = if (show_y_title) "Species" else NULL, y = y_label) +
      ylim(y_limits)
  }

  n_sp <- length(species_order)
  orig_theme <- theme_get()
  theme_update(legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal")

  if (n_sp > 1L) {
    split_idx <- ceiling(n_sp / 2)
    df1 <- df %>% filter(as.integer(species) <= split_idx)
    df2 <- df %>% filter(as.integer(species) > split_idx)
    p1 <- build_panel(df1, TRUE)
    p2 <- build_panel(df2, FALSE)
    final_plot <- p1 + p2 + plot_layout(ncol = 2, guides = "collect")
    ggsave(output_filename, plot = final_plot, width = 14, height = 9, dpi = 300)
  } else {
    final_plot <- build_panel(df, TRUE)
    ggsave(output_filename, plot = final_plot, width = 8, height = 5, dpi = 300)
  }

  theme_set(orig_theme)
}

plot_raw_performance(final_data_auc, "auc", "AUC", file.path(output_plot_dir, "auc.png"))
plot_raw_performance(final_data_auprc, "auprc", "AUPRC", file.path(output_plot_dir, "auprc.png"))


# -------------------------------------------------------------------------
# (3) Calculate Percentage Improvement
# -------------------------------------------------------------------------
prepare_diff_data <- function(df, metric_col) {
  df_wide <- df %>%
    select(species, test_repeat, method, all_of(metric_col)) %>%
    tidyr::pivot_wider(names_from = method, values_from = all_of(metric_col))

  if (!"lat-long" %in% colnames(df_wide)) stop("lat-long method missing from data")

  baseline_values <- df_wide[["lat-long"]]
  methods_to_compare <- setdiff(names(df_wide), c("species", "test_repeat"))

  df_diff <- df_wide
  for (m in methods_to_compare) {
    df_diff[[m]] <- ((df_diff[[m]] - baseline_values) / baseline_values) * 100
  }

  df_diff_long <- df_diff %>%
    tidyr::pivot_longer(
      cols = all_of(methods_to_compare),
      names_to = "method",
      values_to = "perc_diff"
    )
  return(df_diff_long)
}

aggregate_by_species <- function(df_long) {
  df_long %>%
    group_by(species, method) %>%
    summarise(mean_perc_diff = mean(perc_diff, na.rm = TRUE), .groups = "drop")
}

aggregate_by_repeat <- function(df_long) {
  df_long %>%
    group_by(test_repeat, method) %>%
    summarise(mean_perc_diff = mean(perc_diff, na.rm = TRUE), .groups = "drop")
}

auc_diff_raw <- prepare_diff_data(final_data_auc, "auc")
auprc_diff_raw <- prepare_diff_data(final_data_auprc, "auprc")

auc_by_species <- aggregate_by_species(auc_diff_raw)
auc_by_repeat <- aggregate_by_repeat(auc_diff_raw)

overall_auc_improvement <- auc_diff_raw %>%
  group_by(method) %>%
  summarise(
    mean_perc_diff = mean(perc_diff, na.rm = TRUE),
    max_perc_diff = max(perc_diff, na.rm = TRUE),
    min_perc_diff = min(perc_diff, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_perc_diff))

write.csv(overall_auc_improvement, file.path(output_plot_dir, "overall_auc_perc_improvement.csv"), row.names = FALSE)
write.csv(auc_by_species, file.path(output_plot_dir, "auc_perc_improvement_by_species.csv"), row.names = FALSE)
write.csv(auc_by_repeat, file.path(output_plot_dir, "auc_perc_improvement_by_repeat.csv"), row.names = FALSE)
cat("Percentage improvement CSVs saved.\n")

auprc_by_species <- aggregate_by_species(auprc_diff_raw)
auprc_by_repeat <- aggregate_by_repeat(auprc_diff_raw)

# -------------------------------------------------------------------------
# (4) Plot Percentage Improvement
# -------------------------------------------------------------------------
plot_improvement <- function(df, y_label, output_filename) {
  method_order <- df %>%
    group_by(method) %>%
    summarise(mean_val = mean(mean_perc_diff, na.rm = TRUE), .groups = "drop") %>%
    arrange(mean_val) %>%
    pull(method)

  df$method <- factor(df$method, levels = method_order)

  p <- ggplot(df, aes(x = method, y = mean_perc_diff, fill = method)) +
    theme_classic() +
    geom_hline(yintercept = 0, linetype = "dashed", lwd = 1, col = "darkgrey") +
    geom_boxplot() +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2, col = "white", bg = "darkred") +
    scale_fill_manual(values = colors, drop = TRUE) +
    theme(
      axis.text.x = element_text(angle = 55, vjust = 1, hjust = 1, size = 11),
      axis.title = element_text(size = 12),
      legend.position = "none"
    ) +
    labs(y = y_label, x = "Algorithm")

  ggsave(output_filename, plot = p, width = 7.5, height = 7, dpi = 300)
}

plot_improvement(auc_by_species, "Average % AUC Improvement", file.path(output_plot_dir, "auc_perc_diff_species.png"))
plot_improvement(auprc_by_species, "Average % AUPRC Improvement", file.path(output_plot_dir, "auprc_perc_diff_species.png"))
plot_improvement(auc_by_repeat, "Average % AUC Improvement", file.path(output_plot_dir, "auc_perc_diff_repeats.png"))
plot_improvement(auprc_by_repeat, "Average % AUPRC Improvement", file.path(output_plot_dir, "auprc_perc_diff_repeats.png"))

mean_auc_species <- auc_by_species %>%
  group_by(method) %>%
  summarise(mean_percentage_difference = mean(mean_perc_diff, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_percentage_difference))

mean_auc_repeats <- auc_by_repeat %>%
  group_by(method) %>%
  summarise(mean_percentage_difference = mean(mean_perc_diff, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_percentage_difference))

write.csv(mean_auc_species, file.path(output_plot_dir, "mean_auc_perc_improvement_by_species.csv"), row.names = FALSE)
write.csv(mean_auc_repeats, file.path(output_plot_dir, "mean_auc_perc_improvement_by_repeats.csv"), row.names = FALSE)
cat("Mean % AUC improvement summary CSVs saved.\n")

# -------------------------------------------------------------------------
# (6) Statistical Significance Heatmap
# -------------------------------------------------------------------------
cat("\n###############################################\n")
cat("GENERATING STATISTICAL SIGNIFICANCE HEATMAP (RAW AUC)\n")
cat("###############################################\n")

stats_df <- final_data_auc
stats_df$method <- factor(stats_df$method)

dunn_res <- dunnTest(auc ~ method, data = stats_df, method = "bh")$res %>%
  separate(Comparison, into = c("Method1", "Method2"), sep = " - ")

clustgeo_pvalues <- dunn_res %>%
  filter(Method1 == "clustGeo" | Method2 == "clustGeo") %>%
  mutate(Compared_To = ifelse(Method1 == "clustGeo", Method2, Method1)) %>%
  select(Compared_To, P.unadj, P.adj) %>%
  arrange(P.adj)

if (nrow(clustgeo_pvalues) > 0L) {
  write.csv(clustgeo_pvalues, file.path(output_plot_dir, "clustGeo_pvalues.csv"), row.names = FALSE)
}
write.csv(dunn_res, file.path(output_plot_dir, "all_pairwise_pvalues.csv"), row.names = FALSE)

support_set <- c("voronoiTessellations", "regionGrowing", "graphDiffusion")
support_pvalues <- dunn_res %>%
  filter(Method1 %in% support_set | Method2 %in% support_set) %>%
  arrange(P.adj)
if (nrow(support_pvalues) > 0L) {
  write.csv(support_pvalues, file.path(output_plot_dir, "support_methods_pvalues.csv"), row.names = FALSE)
}
cat("P-value CSVs saved.\n")

dunn_res_inv <- dunn_res
dunn_res_inv$Method1 <- dunn_res$Method2
dunn_res_inv$Method2 <- dunn_res$Method1
dunn_res_full <- bind_rows(dunn_res, dunn_res_inv)

method_perf_order <- stats_df %>%
  group_by(method) %>%
  summarise(mean_val = mean(auc, na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_val) %>%
  pull(method)

dunn_res_full$Method1 <- factor(dunn_res_full$Method1, levels = method_perf_order)
dunn_res_full$Method2 <- factor(dunn_res_full$Method2, levels = method_perf_order)

dunn_res_final <- dunn_res_full %>%
  filter(as.numeric(Method2) > as.numeric(Method1)) %>%
  mutate(
    stars = case_when(
      P.adj < 0.001 ~ "***",
      P.adj < 0.01  ~ "**",
      P.adj < 0.05  ~ "*",
      TRUE          ~ "-"
    ),
    label_color = ifelse(P.adj < 0.05, "white", "black")
  )

dummy_legend_data <- data.frame(
  Method1 = method_perf_order[1],
  Method2 = method_perf_order[2],
  P.adj = NA,
  stars = factor(c("-", "*", "**", "***"), levels = c("-", "*", "**", "***")),
  label_color = "black"
)

p_heatmap <- ggplot() +
  geom_tile(data = dunn_res_final, aes(x = Method1, y = Method2, fill = P.adj), color = "lightgrey") +
  scale_fill_gradientn(
    colors = c("darkred", "red", "orange", "white"),
    values = c(0, 0.1, 0.5, 1),
    limits = c(0, 0.1),
    oob = scales::squish,
    name = "Adj. p-value"
  ) +
  geom_text(data = dunn_res_final, aes(x = Method1, y = Method2, label = stars, color = label_color), size = 5, vjust = 0.75) +
  scale_color_identity() +
  geom_text(
    data = dummy_legend_data,
    aes(x = Method1, y = Method2, label = stars, alpha = stars),
    color = "black",
    size = 0,
    key_glyph = "text"
  ) +
  scale_alpha_manual(
    name = "Significance",
    values = c("-" = 0, "*" = 0, "**" = 0, "***" = 0),
    breaks = c("-", "*", "**", "***"),
    labels = c("p >= 0.05", "p < 0.05", "p < 0.01", "p < 0.001"),
    drop = FALSE
  ) +
  guides(
    fill = guide_colorbar(order = 1),
    alpha = guide_legend(
      order = 2,
      override.aes = list(
        label = c("-", "*", "**", "***"),
        alpha = 1,
        size = 6
      )
    )
  ) +
  scale_x_discrete(drop = FALSE, breaks = method_perf_order[-length(method_perf_order)]) +
  scale_y_discrete(drop = FALSE, limits = rev(levels(dunn_res_full$Method2)),
                   breaks = method_perf_order[-1]) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank(),
    legend.box = "vertical",
    legend.margin = margin(),
    legend.spacing = unit(1.0, "cm"),
    legend.box.spacing = unit(0.1, "cm")
  ) +
  labs(title = NULL, x = NULL, y = NULL)

ggsave(file.path(output_plot_dir, "significance.png"), plot = p_heatmap, width = 9.5, height = 8.5, dpi = 300)
cat("Significance heatmap saved (significance.png).\n")


# -------------------------------------------------------------------------
# (7) Species Traits Plots (Mixed-Effects Models on RAW AUC)
# -------------------------------------------------------------------------
cat("\n###############################################\n")
cat("GENERATING TRAITS ANALYSIS PLOTS (RAW AUC, Mixed-Effects)\n")
cat("###############################################\n")

trait_df <- final_data_auc %>%
  group_by(species, method) %>%
  summarise(mean_auc = mean(auc, na.rm = TRUE), .groups = "drop") %>%
  left_join(species_map, by = c("species" = "Species")) %>%
  mutate(
    Prevalence.Level = recode(Prevalence.Level, "l" = "Low", "m" = "Medium", "h" = "High"),
    Habitat = recode(Habitat, "e" = "Seral", "f" = "Forest"),
    Generalist.Specialist = recode(Generalist.Specialist, "g" = "Generalist", "s" = "Specialist"),
    Home.Range = recode(Home.Range, "s" = "Small", "m" = "Medium", "l" = "Large")
  )

trait_df$Prevalence.Level <- factor(trait_df$Prevalence.Level, levels = c("Low", "Medium", "High"))
trait_df$Home.Range <- factor(trait_df$Home.Range, levels = c("Small", "Medium", "Large"))
trait_df$Habitat <- factor(trait_df$Habitat, levels = c("Forest", "Seral"))
trait_df$Generalist.Specialist <- factor(trait_df$Generalist.Specialist, levels = c("Generalist", "Specialist"))

trait_df <- trait_df %>% filter(method %in% active_alg_order)
trait_df$method <- factor(trait_df$method, levels = active_alg_order)

sjPlot::set_theme(base = theme_classic() + theme(legend.direction = "horizontal"), axis.angle.x = 0, legend.pos = "bottom")

tryCatch({
  m_prev <- lmer(mean_auc ~ method:Prevalence.Level + (1 | species), data = trait_df, control = lmerControl(check.rankX = "silent.drop.cols"))
  m_hab  <- lmer(mean_auc ~ method:Habitat + (1 | species), data = trait_df, control = lmerControl(check.rankX = "silent.drop.cols"))
  m_spec <- lmer(mean_auc ~ method:Generalist.Specialist + (1 | species), data = trait_df, control = lmerControl(check.rankX = "silent.drop.cols"))
  m_home <- lmer(mean_auc ~ method:Home.Range + (1 | species), data = trait_df, control = lmerControl(check.rankX = "silent.drop.cols"))

  plot_lmer_effects <- function(model, trait_col, title_str) {
    model_colors <- unname(colors[levels(trait_df$method)])
    sjPlot::plot_model(
      model,
      type = "pred",
      terms = c(trait_col, "method"),
      title = title_str,
      axis.title = c(title_str, "AUC"),
      colors = model_colors,
      dodge = 0.65,
      legend.title = "Algorithm"
    ) + guides(color = guide_legend(nrow = 2, byrow = TRUE))
  }

  p_prev <- plot_lmer_effects(m_prev, "Prevalence.Level", "Prevalence")
  p_hab  <- plot_lmer_effects(m_hab, "Habitat", "Habitat")
  p_spec <- plot_lmer_effects(m_spec, "Generalist.Specialist", "Generalist/Specialist")
  p_home <- plot_lmer_effects(m_home, "Home.Range", "Home Range")

  p_traits <- ((p_prev + p_hab) / (p_spec + p_home)) +
    plot_layout(guides = "collect") +
    plot_annotation(title = NULL)

  ggsave(file.path(output_plot_dir, "traits.png"), plot = p_traits, width = 13, height = 10.5, dpi = 300)
  cat("Traits plot saved.\n")
}, error = function(e) {
  cat("Skipping Traits Plot (insufficient species/levels for mixed model):", conditionMessage(e), "\n")
})


# -------------------------------------------------------------------------
# (8) BO Parameter Summaries & Kappa Comparison Plot
# -------------------------------------------------------------------------
cat("\n###############################################\n")
cat("GENERATING KAPPA PLOTS & BO PARAMETER SUMMARIES\n")
cat("###############################################\n")

# 8a. ClustGeo BO Best Kappa Summary
clustgeo_bo_file <- file.path(output_dir, "clustGeo_params.csv")
clustgeo_kappa <- NULL
if (file.exists(clustgeo_bo_file)) {
  clustgeo_hist <- read.csv(clustgeo_bo_file)

  clustgeo_kappa <- clustgeo_hist %>%
    group_by(species) %>%
    slice_max(AUC, n = 1, with_ties = FALSE) %>%
    mutate(kappa_bayes = as.numeric(kappa)) %>%
    select(species, kappa_bayes, rho, AUC) %>%
    ungroup()

  write.csv(clustgeo_kappa, file.path(output_plot_dir, "clustGeo_best_params.csv"), row.names = FALSE)
  cat("Saved clustGeo_best_params.csv\n")
} else {
  cat("Skipping ClustGeo BO Summary: clustGeo_params.csv not found.\n")
}

# 8b. Unified Spatial Support BO Best Kappa Summary & Comparison Plot
support_bo_file <- file.path(output_dir, "BayesOptSupport_params.csv")
if (file.exists(support_bo_file)) {
  support_hist <- read.csv(support_bo_file)

  support_best <- support_hist %>%
    group_by(species, method) %>%
    slice_max(AUC, n = 1, with_ties = FALSE) %>%
    ungroup()

  write.csv(support_best, file.path(output_plot_dir, "BayesOptSupport_best_params.csv"), row.names = FALSE)
  cat("Saved BayesOptSupport_best_params.csv\n")

  bo_kappa_df <- support_best %>%
    select(species, method, kappa)

  if (!is.null(clustgeo_kappa)) {
    bo_kappa_df <- bind_rows(
      bo_kappa_df,
      clustgeo_kappa %>% transmute(species = species, method = "clustGeo", kappa = kappa_bayes)
    )
  }

  bo_kappa_df <- bo_kappa_df %>%
    left_join(species_map %>% select(Species, Abbreviation), by = c("species" = "Abbreviation")) %>%
    mutate(species = ifelse(!is.na(Species), Species, species)) %>%
    select(-Species)

  bo_method_levels <- intersect(
    c("clustGeo", "voronoiTessellations", "regionGrowing", "graphDiffusion"),
    unique(bo_kappa_df$method)
  )
  bo_kappa_df$method <- factor(bo_kappa_df$method, levels = bo_method_levels)

  p_kappa_support <- ggplot(bo_kappa_df, aes(x = method, y = kappa, fill = method)) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.8, shape = 21, color = "black", alpha = 0.8) +
    scale_fill_manual(values = colors, drop = TRUE) +
    theme_classic() +
    labs(
      x = "Algorithm",
      y = "Optimal Cluster Count (% of Unique Locations / Seed Cells)"
    ) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1, size = 11),
      axis.title = element_text(size = 12),
      legend.position = "none"
    )

  ggsave(file.path(output_plot_dir, "kappa_support_methods.png"), plot = p_kappa_support, width = 7, height = 6, dpi = 300)
  cat("Unified spatial support kappa plot saved (kappa_support_methods.png).\n")

  # Optimal R_max by method and by ecological Home Range
  if ("R_max" %in% names(support_best)) {
    support_traits <- support_best %>%
      left_join(species_map %>% select(Species, Abbreviation, Home.Range, territory.size),
                by = c("species" = "Abbreviation")) %>%
      mutate(
        Home.Range = factor(recode(Home.Range, "s" = "Small", "m" = "Medium", "l" = "Large"),
                            levels = c("Small", "Medium", "Large")),
        method = factor(method, levels = intersect(c("voronoiTessellations", "regionGrowing", "graphDiffusion"), unique(method)))
      )

    p_rmax <- ggplot(support_traits, aes(x = method, y = R_max, fill = method)) +
      geom_boxplot(alpha = 0.8, outlier.shape = NA) +
      geom_jitter(width = 0.15, size = 1.8, shape = 21, color = "black", alpha = 0.8) +
      scale_y_log10(breaks = c(150, 250, 400, 650, 1000, 1600, 2500)) +
      scale_fill_manual(values = colors, drop = TRUE) +
      theme_classic() +
      labs(x = "Algorithm", y = "Optimal Spatial Reach R_max (m, log scale)") +
      theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")
    ggsave(file.path(output_plot_dir, "rmax_support_methods.png"), plot = p_rmax, width = 7, height = 6, dpi = 300)

    if (length(unique(na.omit(support_traits$Home.Range))) > 1L) {
      p_rmax_hr <- ggplot(support_traits %>% filter(!is.na(Home.Range)),
                          aes(x = Home.Range, y = R_max, fill = method)) +
        geom_boxplot(alpha = 0.8) +
        scale_y_log10(breaks = c(150, 250, 400, 650, 1000, 1600, 2500)) +
        scale_fill_manual(values = colors, drop = TRUE) +
        theme_classic() +
        labs(x = "Species Home Range", y = "Optimal R_max (m, log scale)", fill = "Algorithm") +
        theme(legend.position = "bottom")
      ggsave(file.path(output_plot_dir, "rmax_by_homerange.png"), plot = p_rmax_hr, width = 8, height = 6, dpi = 300)
    }
  }

  # Optimal normalized merge ratio u in [0, 1]
  if ("u" %in% names(support_best)) {
    p_u <- ggplot(support_best %>% mutate(method = factor(method, levels = intersect(c("voronoiTessellations", "regionGrowing", "graphDiffusion"), unique(method)))),
                  aes(x = method, y = u, fill = method)) +
      geom_boxplot(alpha = 0.8, outlier.shape = NA) +
      geom_jitter(width = 0.15, size = 1.8, shape = 21, color = "black", alpha = 0.8) +
      scale_fill_manual(values = colors, drop = TRUE) +
      theme_classic() +
      labs(x = "Algorithm", y = "Optimal Normalized Merge Ratio u (0 = K0, 1 = N0)") +
      theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")
    ggsave(file.path(output_plot_dir, "u_support_methods.png"), plot = p_u, width = 7, height = 6, dpi = 300)
  }

  # Optimal gamma (regionGrowing) and eta (graphDiffusion)
  if (all(c("gamma", "eta") %in% names(support_best))) {
    sens_df <- support_best %>%
      filter(method %in% c("regionGrowing", "graphDiffusion")) %>%
      mutate(param_val = ifelse(method == "regionGrowing", gamma, eta),
             param_label = ifelse(method == "regionGrowing", "regionGrowing (gamma)", "graphDiffusion (eta)"))
    if (nrow(sens_df) > 0L) {
      p_sens <- ggplot(sens_df, aes(x = param_label, y = param_val + 0.01, fill = method)) +
        geom_boxplot(alpha = 0.8, outlier.shape = NA) +
        geom_jitter(width = 0.15, size = 1.8, shape = 21, color = "black", alpha = 0.8) +
        scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = c("0", "0.1", "1", "10")) +
        scale_fill_manual(values = colors, drop = TRUE) +
        theme_classic() +
        labs(x = "Method (Sensitivity Parameter)", y = "Optimal Sensitivity Value (log10(val + 0.01))") +
        theme(legend.position = "none")
      ggsave(file.path(output_plot_dir, "sensitivity_support_methods.png"), plot = p_sens, width = 6.5, height = 6, dpi = 300)
    }
  }
  
} else {
  cat("Skipping Support Kappa Plot: BayesOptSupport_params.csv not found.\n")
}


# -------------------------------------------------------------------------
# (9) Generate Maps
# -------------------------------------------------------------------------
cat("\n###############################################\n")
cat("GENERATING SPECIES MAPS\n")
cat("###############################################\n")

params_df <- read.csv(file.path(output_dir, "estimated_parameters.csv"))

# Only generate maps for species present in estimated_parameters.csv
species_list <- intersect(as.character(species_map$Abbreviation), unique(as.character(params_df$species)))

albers_crs_str <- "+proj=aea +lat_1=42 +lat_2=48 +lon_0=-122 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs"
wgs84_crs_str <- "EPSG:4326"
boundary_shapefile_path <- file.path("state_covariate_raster", "boundary", "boundary.shp")

state_cov_raster_raw <- terra::rast(file.path("state_covariate_raster", "state_covariates.tif"))
names(state_cov_raster_raw) <- c("elevation", "TCB", "TCG", "TCW", "TCA")
cov_tif_albers_raw <- terra::project(state_cov_raster_raw, albers_crs_str, method = "bilinear", res = 100)

cov_tif_albers <- cov_tif_albers_raw
for (nm in names(cov_tif_albers)) {
  mu <- mean(values(cov_tif_albers[[nm]]), na.rm = TRUE)
  sd_val <- sd(values(cov_tif_albers[[nm]]), na.rm = TRUE)
  cov_tif_albers[[nm]] <- (cov_tif_albers[[nm]] - mu) / sd_val
}

valid_boundary <- terra::vect(boundary_shapefile_path)
valid_boundary_proj <- terra::project(valid_boundary, albers_crs_str)
cov_tif_albers <- terra::mask(cov_tif_albers, valid_boundary_proj)
cov_tif_albers <- terra::crop(cov_tif_albers, valid_boundary_proj)

cell_area_km2 <- (100 / 1000) * (100 / 1000)

bg_raster_wgs84 <- terra::project(state_cov_raster_raw[["elevation"]], wgs84_crs_str)
valid_boundary_wgs84 <- terra::project(valid_boundary, wgs84_crs_str)
bg_raster_wgs84 <- terra::mask(bg_raster_wgs84, valid_boundary_wgs84)
bg_raster_wgs84 <- terra::crop(bg_raster_wgs84, valid_boundary_wgs84)
bbox_full <- terra::ext(bg_raster_wgs84)
bg_df_wgs84 <- as.data.frame(bg_raster_wgs84, xy = TRUE, na.rm = TRUE)

candidate_map_methods <- c(
  "1to10", "2to10", "2to10-sameObs", "1-kmSq", "lat-long",
  "rounded-4", "DBSC", "clustGeo",
  "voronoiTessellations", "regionGrowing", "graphDiffusion"
)
available_map_methods <- unique(params_df$method)
methods_for_maps <- intersect(candidate_map_methods, available_map_methods)

map_ncol <- 4L
map_nrow <- max(1L, as.integer(ceiling(length(methods_for_maps) / map_ncol)))

predict_occuPPM_lambda <- function(cov_stack, param_row, state_covs, cell_area) {
  intercept <- param_row$state_intercept
  betas <- as.numeric(param_row[state_covs])
  lin_pred <- cov_stack[[1]] * 0 + intercept
  for (i in seq_along(state_covs)) {
    lin_pred <- lin_pred + (cov_stack[[state_covs[i]]] * betas[i])
  }
  lambda_rast <- exp(lin_pred) * cell_area
  names(lambda_rast) <- "lambda"
  return(lambda_rast)
}

for (sp in species_list) {

  cat(sprintf("Generating map for %s ...\n", sp))
  train_file <- file.path("checklist_data", "species", sp, paste0(sp, "_zf_filtered_region_2017.csv"))
  test_file  <- file.path("checklist_data", "species", sp, paste0(sp, "_zf_filtered_region_2018.csv"))

  if (!file.exists(train_file) || !file.exists(test_file)) next

  obs_train <- read.delim(train_file, sep = ",")
  obs_test  <- read.delim(test_file, sep = ",")

  obs_train$observation_count <- as.character(obs_train$observation_count)
  obs_test$observation_count  <- as.character(obs_test$observation_count)

  obs_train <- obs_train[!is.na(obs_train$duration_minutes) & obs_train$observation_date >= "2017-05-15" & obs_train$observation_date <= "2017-07-09", ]
  obs_test  <- obs_test[!is.na(obs_test$duration_minutes) & obs_test$observation_date >= "2018-05-15" & obs_test$observation_date <= "2018-07-09", ]

  pts_df <- bind_rows(obs_train, obs_test) %>%
    mutate(
      species_observed_label = ifelse(species_observed == 1 | species_observed == TRUE, "Detection", "Non-detection"),
      species_observed_label = factor(species_observed_label, levels = c("Non-detection", "Detection"))
    ) %>%
    arrange(species_observed_label)

  obs_plot <- ggplot() +
    geom_rect(aes(xmin = bbox_full$xmin, xmax = bbox_full$xmax, ymin = bbox_full$ymin, ymax = bbox_full$ymax), fill = "darkgray", show.legend = FALSE) +
    geom_raster(data = bg_df_wgs84, aes(x = x, y = y), fill = "#E6E6E6", show.legend = FALSE) +
    geom_point(data = pts_df, aes(x = longitude, y = latitude, color = species_observed_label, shape = species_observed_label, fill = species_observed_label, size = species_observed_label), show.legend = TRUE) +
    scale_color_manual(name = "Observation", values = c("Detection" = "black", "Non-detection" = "black")) +
    scale_fill_manual(name = "Observation", values = c("Detection" = "#39FF14", "Non-detection" = "#83A1CD")) +
    scale_shape_manual(name = "Observation", values = c("Detection" = 24, "Non-detection" = 22)) +
    scale_size_manual(name = "Observation", values = c("Detection" = 3, "Non-detection" = 2)) +
    labs(title = "Species Observations") +
    theme_void() +
    coord_fixed(ratio = 1.0, xlim = c(bbox_full$xmin, bbox_full$xmax), ylim = c(bbox_full$ymin, bbox_full$ymax), expand = FALSE) +
    theme(
      plot.title = element_text(hjust = 0.5, vjust = -25, face = "bold", size = 18),
      legend.position = "inside", legend.position.inside = c(0.5, -0.125), legend.direction = "vertical",
      legend.text = element_text(size = 14), legend.title = element_text(size = 14, margin = margin(l = 20, b = 10)),
      legend.spacing.x = unit(3, "cm"), legend.key.size = unit(1, "cm")
    )

  psi_plots <- list()
  sp_params <- params_df %>% filter(species == sp)

  for (i in seq_along(methods_for_maps)) {
    m_label <- methods_for_maps[i]
    m_param <- sp_params %>% filter(method == m_label)

    if (nrow(m_param) == 0L) {
      psi_plots[[i]] <- ggplot() + theme_void() + labs(title = m_label) + theme(plot.title = element_text(hjust = 0.5, size = 14))
      next
    }

    lambda_base <- predict_occuPPM_lambda(cov_tif_albers, m_param, c("elevation", "TCB", "TCG", "TCW", "TCA"), cell_area_km2)
    lambda_agg <- terra::aggregate(lambda_base, fact = 5, fun = "sum", na.rm = TRUE)
    psi_rast_albers <- 1 - exp(-lambda_agg)

    psi_rast_wgs84 <- terra::project(psi_rast_albers, wgs84_crs_str)
    psi_rast_wgs84 <- terra::mask(psi_rast_wgs84, valid_boundary_wgs84)
    psi_rast_wgs84 <- terra::crop(psi_rast_wgs84, valid_boundary_wgs84)
    psi_df <- as.data.frame(psi_rast_wgs84, xy = TRUE, na.rm = TRUE)
    names(psi_df)[3] <- "psi"

    psi_plots[[i]] <- ggplot() +
      geom_rect(aes(xmin = bbox_full$xmin, xmax = bbox_full$xmax, ymin = bbox_full$ymin, ymax = bbox_full$ymax), fill = "darkgray", show.legend = FALSE) +
      geom_raster(data = psi_df, aes(x = x, y = y, fill = psi)) +
      scale_fill_viridis_c(option = "B", limits = c(0.0, 1.0), name = "Occupancy Probability") +
      theme_void() +
      coord_fixed(ratio = 1.0, xlim = c(bbox_full$xmin, bbox_full$xmax), ylim = c(bbox_full$ymin, bbox_full$ymax), expand = FALSE) +
      labs(title = m_label) +
      theme(
        legend.position = "bottom", legend.text = element_text(size = 14), legend.title = element_text(size = 14, vjust = 1),
        legend.key.width = unit(1.25, "cm"), legend.box.margin = margin(t = 20), plot.title = element_text(hjust = 0.5, size = 15, face = "bold")
      )
  }

  grid_p <- ggarrange(plotlist = psi_plots, nrow = map_nrow, ncol = map_ncol, common.legend = TRUE, legend = "bottom")
  final <- (obs_plot + grid_p + plot_layout(nrow = 1, widths = c(1, 3.5)))
  ggsave(file.path(map_output_dir, paste0(sp, ".png")), plot = final, width = 18, height = max(9.5, 4.2 * map_nrow), dpi = 300)

  # Multi-scale faceted plot
  target_res <- c(100, 200, 500, 1000, 2500)
  all_psi_data <- list()
  plot_idx <- 1

  for (i in seq_along(methods_for_maps)) {
    for (res in target_res) {
      m_label <- methods_for_maps[i]
      m_param <- sp_params %>% filter(method == m_label)

      if (nrow(m_param) == 0L) next

      lambda_100 <- predict_occuPPM_lambda(cov_tif_albers, m_param, c("elevation", "TCB", "TCG", "TCW", "TCA"), cell_area_km2)
      lambda_agg <- if (res == 100) {
        lambda_100
      } else {
        terra::aggregate(lambda_100, fact = res / 100, fun = "sum", na.rm = TRUE)
      }
      psi_agg <- 1 - exp(-lambda_agg)

      psi_rast_wgs84 <- terra::project(psi_agg, wgs84_crs_str)
      psi_rast_wgs84 <- terra::mask(psi_rast_wgs84, valid_boundary_wgs84)
      psi_rast_wgs84 <- terra::crop(psi_rast_wgs84, valid_boundary_wgs84)

      if (terra::ncell(psi_rast_wgs84) > 2000000) {
        plot_agg_factor <- ceiling(sqrt(terra::ncell(psi_rast_wgs84) / 2000000))
        psi_rast_wgs84 <- terra::aggregate(psi_rast_wgs84, fact = plot_agg_factor, fun = "mean", na.rm = TRUE)
      }

      psi_df <- as.data.frame(psi_rast_wgs84, xy = TRUE, na.rm = TRUE)
      names(psi_df)[3] <- "psi"
      psi_df$method <- m_label
      psi_df$resolution <- paste0(res, "m")

      all_psi_data[[plot_idx]] <- psi_df
      plot_idx <- plot_idx + 1

      rm(lambda_100, lambda_agg, psi_agg, psi_rast_wgs84, psi_df)
    }
  }

  if (length(all_psi_data) > 0L) {
    final_psi_df <- do.call(rbind, all_psi_data)
    rm(all_psi_data)
    gc()

    final_psi_df$method <- factor(final_psi_df$method, levels = methods_for_maps)
    final_psi_df$resolution <- factor(final_psi_df$resolution, levels = paste0(target_res, "m"))

    bg_df <- data.frame(
      xmin = bbox_full$xmin, xmax = bbox_full$xmax,
      ymin = bbox_full$ymin, ymax = bbox_full$ymax
    )

    final_scales <- ggplot() +
      geom_rect(data = bg_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "darkgray", inherit.aes = FALSE) +
      geom_raster(data = final_psi_df, aes(x = x, y = y, fill = psi)) +
      scale_fill_viridis_c(option = "B", limits = c(0.0, 1.0), name = "Occupancy Probability") +
      facet_grid(method ~ resolution, switch = "y", drop = FALSE) +
      theme_void() +
      coord_fixed(ratio = 1.0, xlim = c(bbox_full$xmin, bbox_full$xmax), ylim = c(bbox_full$ymin, bbox_full$ymax), expand = FALSE) +
      theme(
        legend.position = "bottom",
        legend.text = element_text(size = 24),
        legend.title = element_text(size = 24, vjust = 1),
        legend.key.width = unit(2, "cm"),
        legend.box.margin = margin(t = 20),
        strip.text.x = element_text(size = 24, face = "bold", margin = margin(b = 10)),
        strip.text.y.left = element_text(size = 24, face = "bold", angle = 90, margin = margin(r = 10)),
        panel.spacing = unit(0.1, "lines"),
        plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(10, 10, 10, 10, "pt")
      )

    ggsave(
      file.path(map_output_dir, paste0(sp, "_scales.png")),
      plot = final_scales,
      width = 11,
      height = max(12, 3.2 * length(methods_for_maps)),
      dpi = 240,
      limitsize = FALSE
    )
    rm(final_psi_df, final_scales, bg_df)
  }

  rm(grid_p, final, obs_plot, psi_plots, pts_df)
  gc()
}

cat("Maps generated.\n")