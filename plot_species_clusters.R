################################################################
# Plot Species Cluster-Based Experiments

# July 2, 2026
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
# 1. Load Data
# -------------------------------------------------------------------------
data <- read.delim(file.path(output_dir, "predictive_performance.csv"), sep = ",", header = T)

# --- Load species descriptions and replace abbreviations with full names ---
species_map <- read.csv("./species_descr_ext.csv")

# Join to get full names. 
data <- data %>%
  left_join(species_map %>% select(Species, Abbreviation), by = c("species" = "Abbreviation")) %>%
  mutate(species = ifelse(!is.na(Species), Species, species)) %>%
  select(-Species)

# Define the manual color scale
colors <- c("forestgreen", "darkgrey", "red", "yellow", "orange", 
            "green", "pink", "cyan", "navy")

names(colors) <- c("BayesOptClustGeo", "DBSC", "best-clustGeo", "rounded-4",
                   "1-kmSq", "2to10-sameObs", "2to10", "1to10", "lat-long")

# -------------------------------------------------------------------------
# (1) Define best-clustGeo
# -------------------------------------------------------------------------

# 1. Separate clustGeo variants (excluding BayesOpt)
cg_data <- data %>% 
  filter(grepl("^clustGeo", method) & method != "BayesOptClustGeo")

# 3. Get the "other" data (everything else)
other_data <- data %>% 
  filter((!grepl("^clustGeo", method) | method == "BayesOptClustGeo"))

# --- Process ClustGeo ---
cg_summary <- cg_data %>%
  group_by(species, method) %>%
  summarise(
    mean_auc = mean(auc, na.rm = TRUE),
    mean_auprc = mean(auprc, na.rm = TRUE),
    .groups = "drop"
  )

# Pick best clustGeo for AUC
best_cg_auc_methods <- cg_summary %>%
  group_by(species) %>%
  slice_max(mean_auc, n = 1, with_ties = FALSE) %>%
  select(species, best_method_auc = method)

# Pick best clustGeo for AUPRC
best_cg_auprc_methods <- cg_summary %>%
  group_by(species) %>%
  slice_max(mean_auprc, n = 1, with_ties = FALSE) %>%
  select(species, best_method_auprc = method)

# Create "best-clustGeo" rows for AUC dataset
best_cg_data_auc <- cg_data %>%
  inner_join(best_cg_auc_methods, by = c("species")) %>%
  filter(method == best_method_auc) %>%
  mutate(method = "best-clustGeo") %>%
  select(-best_method_auc)

# Create "best-clustGeo" rows for AUPRC dataset
best_cg_data_auprc <- cg_data %>%
  inner_join(best_cg_auprc_methods, by = c("species")) %>%
  filter(method == best_method_auprc) %>%
  mutate(method = "best-clustGeo") %>%
  select(-best_method_auprc)

# --- Combine all data ---
final_data_auc <- bind_rows(other_data, best_cg_data_auc)
final_data_auprc <- bind_rows(other_data, best_cg_data_auprc)

# -------------------------------------------------------------------------
# (1.5) Save Best clustGeo Parameters to CSV
# -------------------------------------------------------------------------
best_params_auc <- best_cg_auc_methods %>%
  mutate(metric = "AUC") %>%
  rename(method = best_method_auc)

best_params_auprc <- best_cg_auprc_methods %>%
  mutate(metric = "AUPRC") %>%
  rename(method = best_method_auprc)

best_params_combined <- bind_rows(best_params_auc, best_params_auprc) %>%
  mutate(params_str = sub("^clustGeo-", "", method)) %>%
  separate(params_str, c("rho", "kappa"), sep = "-") %>%
  select(species, metric, method, rho, kappa)

write.csv(best_params_combined, file.path(output_plot_dir, "best-clustGeo_params.csv"), row.names = FALSE)
cat("Best clustGeo parameters saved.\n")

# -------------------------------------------------------------------------
# (2) Plot Raw AUC and AUPRC
# -------------------------------------------------------------------------
plot_raw_performance <- function(df, metric_col, y_label, output_filename) {
  
  species_order <- df %>%
    group_by(species) %>%
    summarise(metric_mean = mean(.data[[metric_col]], na.rm = TRUE)) %>%
    arrange(metric_mean) %>%
    pull(species)
  
  df$species <- factor(df$species, levels = species_order)
  
  # UPDATED ALGORITHM ORDER
  alg_order <- c("lat-long", "1-kmSq", "DBSC", "1to10", "2to10-sameObs", 
                 "2to10", "rounded-4", "BayesOptClustGeo", "best-clustGeo")
  
  df <- df %>% filter(method %in% alg_order)
  df$method <- factor(df$method, levels = alg_order)
  

  
  # --- Calculate the global min and max for the axis limits ---
  y_limits <- c(min(df[[metric_col]], na.rm = TRUE), max(df[[metric_col]], na.rm = TRUE))
  
  # --- SPLIT DATA FOR TWO PANELS ---
  # Group 1: First 16 species based on the sorted order
  df1 <- df %>% filter(as.integer(species) <= 16)
  # Group 2: Remaining species (next 15)
  df2 <- df %>% filter(as.integer(species) > 16)
  
  # Helper function to build individual plot panels
  build_panel <- function(data_subset, show_y_title) {
    ggplot(data_subset, aes(x = species, y = .data[[metric_col]], fill = method)) +
      geom_boxplot(outlier.size = 0.5, lwd = 0.3) +
      theme_classic() +
      coord_flip() +
      scale_fill_manual(values = colors) +
      theme(
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 14),
        legend.position = "bottom",
        legend.title = element_blank()
      ) +
      labs(x = if(show_y_title) "Species" else NULL, y = y_label) +
      ylim(y_limits) # <-- Apply the global limits here
  }

  # Create left and right plots
  p1 <- build_panel(df1, TRUE)
  p2 <- build_panel(df2, FALSE)
  
  # Temporarily update the global theme so patchwork's collected legend inherits it
  orig_theme <- theme_get()
  theme_update(legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal")
  
  final_plot <- p1 + p2 + plot_layout(ncol = 2, guides = "collect")
  
  # Adjusted dimensions: wider and slightly shorter to accommodate the side-by-side layout
  ggsave(output_filename, plot = final_plot, width = 12, height = 8, dpi = 300)
  
  # Restore the original global theme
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
  
  if(!"lat-long" %in% colnames(df_wide)) stop("lat-long method missing from data")
  
  baseline_values <- df_wide[["lat-long"]]
  methods_to_compare <- setdiff(names(df_wide), c("species", "test_repeat"))
  
  df_diff <- df_wide
  for(m in methods_to_compare) {
    df_diff[[m]] <- ((df_diff[[m]] - baseline_values) / baseline_values) * 100
  }
  
  df_diff_long <- df_diff %>%
    tidyr::pivot_longer(cols = all_of(methods_to_compare), 
                        names_to = "method", 
                        values_to = "perc_diff")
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

auc_diff_raw   <- prepare_diff_data(final_data_auc, "auc")
auprc_diff_raw <- prepare_diff_data(final_data_auprc, "auprc")

auc_by_species <- aggregate_by_species(auc_diff_raw)
auc_by_repeat  <- aggregate_by_repeat(auc_diff_raw)

# --- EXTRACTION: Save % Improvement to CSV ---
# Calculate overall average and max % improvement across all runs for each method
overall_auc_improvement <- auc_diff_raw %>%
  group_by(method) %>%
  summarise(
    mean_perc_diff = mean(perc_diff, na.rm = TRUE),
    max_perc_diff = max(perc_diff, na.rm = TRUE),
    min_perc_diff = min(perc_diff, na.rm = TRUE)
  ) %>%
  arrange(desc(mean_perc_diff))

# Save the overall summary
write.csv(overall_auc_improvement, file.path(output_plot_dir, "overall_auc_perc_improvement.csv"), row.names = FALSE)

# Save the grouped summaries that the script already calculated
write.csv(auc_by_species, file.path(output_plot_dir, "auc_perc_improvement_by_species.csv"), row.names = FALSE)
write.csv(auc_by_repeat, file.path(output_plot_dir, "auc_perc_improvement_by_repeat.csv"), row.names = FALSE)
cat("Percentage improvement CSVs saved.\n")
# ---------------------------------------------

auprc_by_species <- aggregate_by_species(auprc_diff_raw)
auprc_by_repeat  <- aggregate_by_repeat(auprc_diff_raw)

# -------------------------------------------------------------------------
# (4) Plot Percentage Improvement
# -------------------------------------------------------------------------
plot_improvement <- function(df, y_label, output_filename) {
  method_order <- df %>%
    group_by(method) %>%
    summarise(mean_val = mean(mean_perc_diff, na.rm = TRUE)) %>%
    arrange(mean_val) %>%
    pull(method)
  
  df$method <- factor(df$method, levels = method_order)
  
  p <- ggplot(df, aes(x = method, y = mean_perc_diff, fill = method)) +
    theme_classic() +
    geom_hline(yintercept = 0, linetype = 'dashed', lwd = 1, col = 'darkgrey') +
    geom_boxplot() +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2, col = "white", bg = "darkred") +
    scale_fill_manual(values = colors) +
    theme(
      axis.text.x = element_text(angle = 55, vjust = 1, hjust = 1, size = 11),
      axis.title = element_text(size = 12),
      legend.position = "none"
    ) +
    labs(y = y_label, x = "Algorithm")
  
  ggsave(output_filename, plot = p, width = 6, height = 7, dpi = 300)
}

plot_improvement(auc_by_species, "Average % AUC Improvement", file.path(output_plot_dir, "auc_perc_diff_species.png"))
plot_improvement(auprc_by_species, "Average % AUPRC Improvement", file.path(output_plot_dir, "auprc_perc_diff_species.png"))
plot_improvement(auc_by_repeat, "Average % AUC Improvement", file.path(output_plot_dir, "auc_perc_diff_repeats.png"))
plot_improvement(auprc_by_repeat, "Average % AUPRC Improvement", file.path(output_plot_dir, "auprc_perc_diff_repeats.png"))

# --- EXTRACTION: (Mean % Improvement) Values (Mean % Improvement) ---

# 1. Calculate the exact mean % improvment values for the SPECIES plot
mean_auc_species <- auc_by_species %>%
  group_by(method) %>%
  summarise(mean_percentage_difference = mean(mean_perc_diff, na.rm = TRUE)) %>%
  arrange(desc(mean_percentage_difference))

# 2. Calculate the exact mean % improvment values for the REPEATS plot
mean_auc_repeats <- auc_by_repeat %>%
  group_by(method) %>%
  summarise(mean_percentage_difference = mean(mean_perc_diff, na.rm = TRUE)) %>%
  arrange(desc(mean_percentage_difference))

# 3. Save these two-column summaries to CSV
write.csv(mean_auc_species, file.path(output_plot_dir, "mean_auc_perc_improvement_by_species.csv"), row.names = FALSE)
write.csv(mean_auc_repeats, file.path(output_plot_dir, "mean_auc_perc_improvement_by_repeats.csv"), row.names = FALSE)

cat("Mean % AUC improvment summary CSVs saved.\n")
# -------------------------------------------------------------
# -------------------------------------------------------------------------
# (6) Statistical Significance Heatmap
# -------------------------------------------------------------------------
cat("\n###############################################\n")
cat("GENERATING STATISTICAL SIGNIFICANCE HEATMAP (RAW AUC)\n")
cat("###############################################\n")

# Use RAW AUC data for the test
stats_df <- final_data_auc

# Ensure factors
stats_df$method <- factor(stats_df$method)

# Run Dunn's Test
dunn_res <- dunnTest(auc ~ method, data = stats_df, method = "bh")$res

# Parse comparisons (e.g., "A - B")
dunn_res <- dunn_res %>%
  separate(Comparison, into = c("Method1", "Method2"), sep = " - ")

# --- EXTRACTION: Save BayesOptClustGeo P-values to CSV ---
# Filter to only show comparisons involving BayesOptClustGeo
bayesopt_pvalues <- dunn_res %>%
  filter(Method1 == "BayesOptClustGeo" | Method2 == "BayesOptClustGeo") %>%
  mutate(
    # Create a clean column showing exactly what it is being compared to
    Compared_To = ifelse(Method1 == "BayesOptClustGeo", Method2, Method1)
  ) %>%
  select(Compared_To, P.unadj, P.adj) %>%
  arrange(P.adj)

# Save the BayesOpt-specific p-values
write.csv(bayesopt_pvalues, file.path(output_plot_dir, "bayesopt_pvalues.csv"), row.names = FALSE)

# Optionally, save the entire matrix of all algorithm comparisons
write.csv(dunn_res, file.path(output_plot_dir, "all_pairwise_pvalues.csv"), row.names = FALSE)
cat("P-value CSVs saved.\n")
# ---------------------------------------------------------

# --- CREATE BOTTOM-LEFT TRIANGLE ---
# 1. Create full matrix directionality
dunn_res_inv <- dunn_res
dunn_res_inv$Method1 <- dunn_res$Method2
dunn_res_inv$Method2 <- dunn_res$Method1
dunn_res_full <- bind_rows(dunn_res, dunn_res_inv)

# 2. Define performance order for axes
method_perf_order <- stats_df %>%
  group_by(method) %>%
  summarise(mean_val = mean(auc)) %>%
  arrange(mean_val) %>%
  pull(method)

dunn_res_full$Method1 <- factor(dunn_res_full$Method1, levels = method_perf_order)
dunn_res_full$Method2 <- factor(dunn_res_full$Method2, levels = method_perf_order)

# 3. Filter for Bottom-Left Triangle indices
dunn_res_final <- dunn_res_full %>%
  filter(as.numeric(Method2) > as.numeric(Method1))
# ----------------------------------

# Add significance stars and label color logic
dunn_res_final <- dunn_res_final %>%
  mutate(
    # Recode p-values to symbols
    stars = case_when(
      P.adj < 0.001 ~ "***",
      P.adj < 0.01  ~ "**",
      P.adj < 0.05  ~ "*",
      TRUE          ~ "-"
    ),
    # Use white text for dark backgrounds (low p-val) and black for light
    label_color = ifelse(P.adj < 0.05, "white", "black")
  )

# -----------------------------------------------------------------------
# Create Dummy Data to force Legend Keys
# -----------------------------------------------------------------------
dummy_legend_data <- data.frame(
  Method1 = method_perf_order[1],
  Method2 = method_perf_order[2],
  P.adj = NA,
  stars = factor(c("-", "*", "**", "***"), levels = c("-", "*", "**", "***")),
  label_color = "black"
)

# Plot Heatmap (Bottom-Left Triangle)
p_heatmap <- ggplot() +
  # 1. Main Tile Layer
  geom_tile(data = dunn_res_final, aes(x = Method1, y = Method2, fill = P.adj), color = "lightgrey") + 
  
  # 2. Fill Scale (Adj. p-value) - ORDER 1
  scale_fill_gradientn(
    colors = c("darkred", "red", "orange", "white"),
    values = c(0, 0.1, 0.5, 1),
    limits = c(0, 0.1),
    oob = scales::squish,
    name = "Adj. p-value"
  ) +
  
  # 3. Main Text Layer (Identity Color) - Visible on Plot
  geom_text(data = dunn_res_final, aes(x = Method1, y = Method2, label = stars, color = label_color), size = 5, vjust = 0.75) +
  scale_color_identity() +
  
  # 4. Dummy Legend Layer (Using dummy_legend_data) - ORDER 2
  # This layer is invisible (size=0) but sets the legend keys.
  geom_text(
    data = dummy_legend_data, 
    aes(x = Method1, y = Method2, label = stars, alpha = stars), 
    color = "black", 
    size = 0,        
    key_glyph = "text" 
  ) +
  
  # Define the Legend Labels (Must match factor level order of dummy data)
  scale_alpha_manual(
    name = "Significance",
    values = c("-"=0, "*"=0, "**"=0, "***"=0), # Invisible in plot
    breaks = c("-", "*", "**", "***"),         # Explicit Order
    labels = c("p >= 0.05", "p < 0.05", "p < 0.01", "p < 0.001"),
    drop = FALSE # Forces all 4 keys to show
  ) +
  
  # Guides to Control Order and Appearance
  guides(
    fill = guide_colorbar(order = 1),
    alpha = guide_legend(
      order = 2, 
      override.aes = list(
        label = c("-", "*", "**", "***"), # Explicitly set symbols (Text glyphs)
        alpha = 1, 
        size = 6
      )
    )
  ) +
  
  # Remove extra labels to clean up triangle edges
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
    legend.spacing = unit(1.0, "cm"),      # Vertical space between the two legends
    legend.box.spacing = unit(0.1, "cm")   # Horizontal space between plot and legend box
  ) +
  labs(
    title = NULL,
    x = NULL, y = NULL
  )

ggsave(file.path(output_plot_dir, "significance.png"), plot = p_heatmap, width = 8, height = 7, dpi = 300)
cat("Significance heatmap saved (significance.png).\n")


# -------------------------------------------------------------------------
# (7) Species Traits Plots (Mixed-Effects Models on RAW AUC)
# -------------------------------------------------------------------------
cat("\n###############################################\n")
cat("GENERATING TRAITS ANALYSIS PLOTS (RAW AUC, Mixed-Effects)\n")
cat("###############################################\n")

# 1. Summarize Raw AUC by Species & Method
trait_df <- final_data_auc %>%
  group_by(species, method) %>%
  summarise(mean_auc = mean(auc, na.rm = TRUE), .groups = "drop") %>%
  left_join(species_map, by = c("species" = "Species"))

# --- RECODE TRAIT LABELS ---
trait_df <- trait_df %>%
  mutate(
    Prevalence.Level = recode(Prevalence.Level, "l"="Low", "m"="Medium", "h"="High"),
    Habitat = recode(Habitat, "e"="Seral", "f"="Forest"),
    Generalist.Specialist = recode(Generalist.Specialist, "g"="Generalist", "s"="Specialist"),
    Home.Range = recode(Home.Range, "s"="Small", "m"="Medium", "l"="Large")
  )

# Set Factor Levels and Order
trait_df$Prevalence.Level <- factor(trait_df$Prevalence.Level, levels=c("Low", "Medium", "High"))
trait_df$Home.Range <- factor(trait_df$Home.Range, levels=c("Small", "Medium", "Large"))
trait_df$Habitat <- factor(trait_df$Habitat, levels=c("Forest", "Seral"))
trait_df$Generalist.Specialist <- factor(trait_df$Generalist.Specialist, levels=c("Generalist", "Specialist"))

# Apply User's Fixed Algorithm Order (INCLUDING lat-long)
alg_order <- c("lat-long", "1-kmSq", "DBSC", "1to10", "2to10-sameObs", 
               "2to10", "rounded-4", "BayesOptClustGeo", "best-clustGeo")

trait_df <- trait_df %>% filter(method %in% alg_order)
trait_df$method <- factor(trait_df$method, levels = alg_order)

# Set global theme for sjPlot
# sjPlot::set_theme(base = theme_classic(), axis.angle.x = 0)

sjPlot::set_theme(base = theme_classic() + theme(legend.direction = "horizontal"), axis.angle.x = 0, legend.pos = "bottom")

# --- RUN LMER MODELS (Response = mean_auc) ---
m_prev <- lmer(mean_auc ~ method:Prevalence.Level + (1|species), data=trait_df, control=lmerControl(check.rankX="silent.drop.cols"))
m_hab  <- lmer(mean_auc ~ method:Habitat + (1|species), data=trait_df, control=lmerControl(check.rankX="silent.drop.cols"))
m_spec <- lmer(mean_auc ~ method:Generalist.Specialist + (1|species), data=trait_df, control=lmerControl(check.rankX="silent.drop.cols"))
m_home <- lmer(mean_auc ~ method:Home.Range + (1|species), data=trait_df, control=lmerControl(check.rankX="silent.drop.cols"))

# Helper for plotting mixed effects with sjPlot (Plots & Lines)
plot_lmer_effects <- function(model, trait_col, title_str) {
  
  # Ensure colors match the exact factor order used in the model
  model_colors <- unname(colors[levels(trait_df$method)])
  
  sjPlot::plot_model(
    model, 
    type = "pred", 
    terms = c(trait_col, "method"), # X-axis = Trait, Group = Method
    title = title_str, 
    axis.title = c(title_str, "AUC"),
    colors = model_colors, 
    dodge = 0.6,
    legend.title = "Algorithm"
  ) 
}

# Create 4 panels
p_prev <- plot_lmer_effects(m_prev, "Prevalence.Level", "Prevalence")
p_hab  <- plot_lmer_effects(m_hab, "Habitat", "Habitat")
p_spec <- plot_lmer_effects(m_spec, "Generalist.Specialist", "Generalist/Specialist")
p_home <- plot_lmer_effects(m_home, "Home.Range", "Home Range")

# Combine with Common Legend
p_traits <- ( (p_prev + p_hab) / (p_spec + p_home) ) + 
  plot_layout(guides = "collect") + 
  plot_annotation(title = NULL)

ggsave(file.path(output_plot_dir, "traits.png"), plot = p_traits, width = 12, height = 10, dpi = 300)
cat("Traits plot saved.\n")


# -------------------------------------------------------------------------
# (8) Kappa Difference Plot & Saving BayesOpt Params
# -------------------------------------------------------------------------
cat("\n###############################################\n")
cat("GENERATING KAPPA DIFFERENCE PLOT\n")
cat("###############################################\n")

# 1. Load best-clustGeo params (Grid Search Best)
grid_kappa <- best_params_combined %>%
  filter(metric == "AUC") %>%
  mutate(kappa_grid = as.numeric(kappa)) %>%
  select(species, kappa_grid)

# 2. Load BayesOpt params
bayes_file <- file.path(output_dir, "BayesOptClustGeo_params.csv")
if(file.exists(bayes_file)) {
  bayes_hist <- read.csv(bayes_file)
  
  # Select best kappa per species (Maximize AUC)
  bayes_kappa <- bayes_hist %>%
    group_by(species) %>%
    slice_max(AUC, n = 1, with_ties = FALSE) %>%
    mutate(kappa_bayes = as.numeric(kappa)) %>%
    select(species, kappa_bayes, rho, AUC)
  
  # --- SAVE BAYES PARAMS SUMMARY (Requested) ---
  write.csv(bayes_kappa, file.path(output_plot_dir, "BayesOptClustGeo_best_params.csv"), row.names = FALSE)
  cat("Saved BayesOptClustGeo_best_params.csv\n")
  
  # 3. Join and Compare
  bayes_kappa_join <- bayes_kappa %>%
    left_join(species_map %>% select(Species, Abbreviation), by = c("species" = "Abbreviation")) %>%
    mutate(species_full = ifelse(!is.na(Species), Species, species)) %>%
    ungroup() %>%
    select(species_full, kappa_bayes)
  
  kappa_comp <- grid_kappa %>%
    inner_join(bayes_kappa_join, by = c("species" = "species_full")) %>%
    mutate(kappa_diff = kappa_grid - kappa_bayes)
  
  # --- SAVE COMPARISON TABLE ---
  write.csv(kappa_comp, file.path(output_plot_dir, "clustGeo_parameter_comparison.csv"), row.names = FALSE)
  
  # 4. Plot
  p_kappa <- ggplot(kappa_comp, aes(x = reorder(species, kappa_diff), y = kappa_diff)) +
    geom_bar(stat = "identity", fill = "steelblue", color = "black", width = 0.7) +
    coord_flip() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    theme_classic() +
    labs(
      title = NULL,
      subtitle = NULL, 
      y = "Difference in Number of Clusters Expressed as Percentage of Unique Locations\n(best-clustGeo - BayesOptClustGeo)",
      x = "Species"
    )
  
  # Save as kappa.png
  ggsave(file.path(output_plot_dir, "kappa.png"), plot = p_kappa, width = 8, height = 8, dpi = 300)
  cat("Kappa difference plot saved (kappa.png).\n")
  
} else {
  cat("Skipping Kappa Plot: BayesOptClustGeo_params.csv not found.\n")
}


# -------------------------------------------------------------------------
# (9) Generate Maps
# -------------------------------------------------------------------------
cat("\n###############################################\n")
cat("GENERATING SPECIES MAPS\n")
cat("###############################################\n")

# Load Parameters
params_df <- read.csv(file.path(output_dir, "estimated_parameters.csv"))

# Load Best clustGeo Definition
if(file.exists(file.path(output_plot_dir, "best-clustGeo_params.csv"))) {
  best_cg_params <- read.csv(file.path(output_plot_dir, "best-clustGeo_params.csv"))
} else {
  best_cg_params <- NULL
}

species_list <- as.character(species_map$Abbreviation)

# Define Spatial Constants
albers_crs_str <- "+proj=aea +lat_1=42 +lat_2=48 +lon_0=-122 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs"
wgs84_crs_str  <- "EPSG:4326"
boundary_shapefile_path <- file.path("state_covariate_raster", "boundary", "boundary.shp")

# Prepare Rasters
state_cov_raster_raw <- terra::rast(file.path("state_covariate_raster", "state_covariates.tif"))
names(state_cov_raster_raw) <- c("elevation", "TCB", "TCG", "TCW", "TCA") 
cov_tif_albers_raw <- terra::project(state_cov_raster_raw, albers_crs_str, method="bilinear", res = 100)

# Standardize (calculates mu and sd on the full raster, matching training)
cov_tif_albers <- cov_tif_albers_raw
for(nm in names(cov_tif_albers)) {
  mu <- mean(values(cov_tif_albers[[nm]]), na.rm=TRUE)
  sd_val <- sd(values(cov_tif_albers[[nm]]), na.rm=TRUE)
  cov_tif_albers[[nm]] <- (cov_tif_albers[[nm]] - mu) / sd_val
}

# Mask and crop the standardized raster
valid_boundary <- terra::vect(boundary_shapefile_path)
valid_boundary_proj <- terra::project(valid_boundary, albers_crs_str)
cov_tif_albers <- terra::mask(cov_tif_albers, valid_boundary_proj)
cov_tif_albers <- terra::crop(cov_tif_albers, valid_boundary_proj)

cell_area_km2 <- (100 / 1000) * (100 / 1000)

# Background for plotting
bg_raster_wgs84 <- terra::project(state_cov_raster_raw[["elevation"]], wgs84_crs_str)
valid_boundary_wgs84 <- terra::project(valid_boundary, wgs84_crs_str)
bg_raster_wgs84 <- terra::mask(bg_raster_wgs84, valid_boundary_wgs84)
bg_raster_wgs84 <- terra::crop(bg_raster_wgs84, valid_boundary_wgs84)
bbox_full <- terra::ext(bg_raster_wgs84)
bg_df_wgs84 <- as.data.frame(bg_raster_wgs84, xy = TRUE, na.rm = TRUE)

methods_for_maps <- c("1to10", "2to10", "2to10-sameObs", "1-kmSq", "lat-long", "rounded-4", "DBSC", "BayesOptClustGeo", "best-clustGeo")

predict_occuPPM_lambda <- function(cov_stack, param_row, state_covs, cell_area) {
  intercept <- param_row$state_intercept
  betas <- as.numeric(param_row[state_covs])
  lin_pred <- cov_stack[[1]] * 0 + intercept
  for(i in seq_along(state_covs)) {
    lin_pred <- lin_pred + (cov_stack[[state_covs[i]]] * betas[i])
  }
  # Return Lambda (Abundance) instead of Psi (Occupancy)
  lambda_rast <- exp(lin_pred) * cell_area
  names(lambda_rast) <- "lambda"
  return(lambda_rast)
}

for (sp in species_list) {
  
  cat(sprintf("Generating map for %s ...\n", sp))
  train_file <- file.path("checklist_data", "species", sp, paste0(sp, "_zf_filtered_region_2017.csv"))
  test_file  <- file.path("checklist_data", "species", sp, paste0(sp, "_zf_filtered_region_2018.csv"))
  
  if(!file.exists(train_file) || !file.exists(test_file)) next
  
  obs_train <- read.delim(train_file, sep=",")
  obs_test  <- read.delim(test_file, sep=",")
  
  # --- Ensure compatible types before binding ---
  obs_train$observation_count <- as.character(obs_train$observation_count)
  obs_test$observation_count <- as.character(obs_test$observation_count)
  # ---------------------------------------------------
  
  obs_train <- obs_train[!is.na(obs_train$duration_minutes) & obs_train$observation_date >= "2017-05-15" & obs_train$observation_date <= "2017-07-09",]
  obs_test  <- obs_test[!is.na(obs_test$duration_minutes) & obs_test$observation_date >= "2018-05-15" & obs_test$observation_date <= "2018-07-09",]
  
  pts_df <- bind_rows(obs_train, obs_test) %>%
    mutate(
      species_observed_label = ifelse(species_observed == 1 | species_observed == TRUE, "Detection", "Non-detection"),
      species_observed_label = factor(species_observed_label, levels = c("Non-detection", "Detection"))
    ) %>% arrange(species_observed_label)
  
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
      legend.text = element_text(size = 14), legend.title = element_text(size = 14, margin = margin(l = 20, b = 10)), legend.spacing.x = unit(3, "cm"), legend.key.size = unit(1, 'cm')
    )
  
  psi_plots <- list()
  sp_params <- params_df %>% filter(species == sp)
  
  full_name_row <- species_map %>% filter(Abbreviation == sp)
  full_name <- if(nrow(full_name_row) > 0) full_name_row$Species[1] else sp
  
  best_cg_row <- best_cg_params %>% filter(species == full_name, metric == "AUC")
  actual_best_method <- if(nrow(best_cg_row) > 0) best_cg_row$method[1] else NA
  
  for (i in seq_along(methods_for_maps)) {
    m_label <- methods_for_maps[i]
    m_lookup <- if (m_label == "best-clustGeo") actual_best_method else m_label
    plot_title <- if (m_label == "best-clustGeo") "best-clustGeo" else m_label
    
    m_param <- sp_params %>% filter(method == m_lookup)
    
    if (nrow(m_param) == 0 || is.na(m_lookup)) {
      psi_plots[[i]] <- ggplot() + theme_void() + labs(title = plot_title) + theme(plot.title = element_text(hjust = 0.5, size = 14))
      next
    }
    
    # psi_rast_albers <- predict_occuPPM_psi(cov_tif_albers, m_param, c("elevation","TCB","TCG","TCW","TCA"), cell_area_km2)

    # 1. Predict abundance (lambda) at the base 100m resolution
    lambda_base <- predict_occuPPM_lambda(cov_tif_albers, m_param, c("elevation","TCB","TCG","TCW","TCA"), cell_area_km2)

    # 2. Aggregate to your desired resolution (e.g., for 500m, use fact = 5)
    lambda_agg <- terra::aggregate(lambda_base, fact = 5, fun = "sum", na.rm = TRUE)

    # 3. Convert aggregated abundance back to occupancy probability (psi)
    psi_rast_albers <- 1 - exp(-lambda_agg)


    psi_rast_wgs84 <- terra::project(psi_rast_albers, wgs84_crs_str)
    psi_rast_wgs84 <- terra::mask(psi_rast_wgs84, valid_boundary_wgs84)
    psi_rast_wgs84 <- terra::crop(psi_rast_wgs84, valid_boundary_wgs84)
    psi_df <- as.data.frame(psi_rast_wgs84, xy = TRUE, na.rm=TRUE)
    names(psi_df)[3] <- "psi"
    
    psi_plots[[i]] <- ggplot() +
      geom_rect(aes(xmin = bbox_full$xmin, xmax = bbox_full$xmax, ymin = bbox_full$ymin, ymax = bbox_full$ymax), fill = "darkgray", show.legend = FALSE) +
      geom_raster(data = psi_df, aes(x = x, y = y, fill = psi)) +
      scale_fill_viridis_c(option = "B", limits = c(0.0, 1.0), name = "Occupancy Probability") +
      theme_void() + 
      coord_fixed(ratio = 1.0, xlim = c(bbox_full$xmin, bbox_full$xmax), ylim = c(bbox_full$ymin, bbox_full$ymax), expand = FALSE) +
      labs(title = plot_title) +
      theme(
        legend.position = "bottom", legend.text = element_text(size = 14), legend.title = element_text(size = 14, vjust = 1), 
        legend.key.width = unit(1.25, "cm"), legend.box.margin = margin(t = 20), plot.title = element_text(hjust = 0.5, size = 15, face = "bold")
      )
  }
  
  grid_p <- ggarrange(plotlist = psi_plots, nrow = 2, ncol = 5, common.legend = TRUE, legend = "bottom")
  final <- (obs_plot + grid_p + plot_layout(nrow = 1, widths = c(1, 3.5)))
  ggsave(file.path(map_output_dir, paste0(sp, ".png")), plot = final, width = 17, height = 9.5, dpi = 300)


  # Define the target resolutions (in meters)
  target_res <- c(100, 200, 500, 1000, 2500)
  
  all_psi_data <- list()
  plot_idx <- 1
  
  for (i in seq_along(methods_for_maps)) {
    for (res in target_res) {
      m_label <- methods_for_maps[i]
      m_lookup <- if (m_label == "best-clustGeo") actual_best_method else m_label
      m_param <- sp_params %>% filter(method == m_lookup)
      
      # If no model parameters exist, skip adding to the list
      # (facet_grid will naturally leave this panel blank/gray)
      if (nrow(m_param) == 0 || is.na(m_lookup)) next
      
      # 1. Predict Lambda
      lambda_100 <- predict_occuPPM_lambda(cov_tif_albers, m_param, c("elevation","TCB","TCG","TCW","TCA"), cell_area_km2)
      
      # 2. Aggregate
      if (res == 100) {
        lambda_agg <- lambda_100
      } else {
        agg_factor <- res / 100
        lambda_agg <- terra::aggregate(lambda_100, fact = agg_factor, fun = "sum", na.rm = TRUE)
      }
      
      # 3. Calculate Psi (Occupancy)
      psi_agg <- 1 - exp(-lambda_agg)
      
      # Prepare for plotting
      psi_rast_wgs84 <- terra::project(psi_agg, wgs84_crs_str)
      psi_rast_wgs84 <- terra::mask(psi_rast_wgs84, valid_boundary_wgs84)
      psi_rast_wgs84 <- terra::crop(psi_rast_wgs84, valid_boundary_wgs84)
      
      
      # --- VISUAL DOWNSAMPLING ---
      # Dynamically calculates the perfect factor to keep pixels under 2M
      if (terra::ncell(psi_rast_wgs84) > 2000000) {
        plot_agg_factor <- ceiling(sqrt(terra::ncell(psi_rast_wgs84) / 2000000))
        psi_rast_wgs84 <- terra::aggregate(psi_rast_wgs84, fact = plot_agg_factor, fun = "mean", na.rm = TRUE)
      }
      
      psi_df <- as.data.frame(psi_rast_wgs84, xy = TRUE, na.rm = TRUE)
      names(psi_df)[3] <- "psi"
      
      # Add identifying columns for facet_grid
      psi_df$method <- m_label
      psi_df$resolution <- paste0(res, "m")
      
      all_psi_data[[plot_idx]] <- psi_df
      plot_idx <- plot_idx + 1
      
      # Clear temporary objects to keep memory lean inside the loop
      rm(lambda_100, lambda_agg, psi_agg, psi_rast_wgs84, psi_df)

    }
  }
  
  # Bind all raster data together into one master dataframe
  final_psi_df <- do.call(rbind, all_psi_data)
  
  # Clear the list to free up active RAM
  rm(all_psi_data)
  gc()

  # Enforce factor levels so the grid is ordered exactly how you want it
  final_psi_df$method <- factor(final_psi_df$method, levels = methods_for_maps)
  final_psi_df$resolution <- factor(final_psi_df$resolution, levels = paste0(target_res, "m"))
  
  # Create a single background rectangle dataframe
  bg_df <- data.frame(
    xmin = bbox_full$xmin, xmax = bbox_full$xmax, 
    ymin = bbox_full$ymin, ymax = bbox_full$ymax
  )
  
  # Generate the single faceted plot
  final_scales <- ggplot() +
    # Draw gray background across all facets
    geom_rect(data = bg_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "darkgray", inherit.aes = FALSE) +
    # Draw raster data
    geom_raster(data = final_psi_df, aes(x = x, y = y, fill = psi)) +
    scale_fill_viridis_c(option = "B", limits = c(0.0, 1.0), name = "Occupancy Probability") +
    # Facet grid: drop = FALSE ensures missing data plots stay gray instead of breaking the grid
    facet_grid(method ~ resolution, switch = "y", drop = FALSE) +
    theme_void() +
    coord_fixed(ratio = 1.0, xlim = c(bbox_full$xmin, bbox_full$xmax), ylim = c(bbox_full$ymin, bbox_full$ymax), expand = FALSE) +
    theme(
      legend.position = "bottom", 
      legend.text = element_text(size = 24), 
      legend.title = element_text(size = 24, vjust = 1), 
      legend.key.width = unit(2, "cm"), 
      legend.box.margin = margin(t = 20), 
      
      # Strip text replaces your individual titles and y-labels
      strip.text.x = element_text(size = 24, face = "bold", margin = margin(b = 10)),
      strip.text.y.left = element_text(size = 24, face = "bold", angle = 90, margin = margin(r = 10)),
      
      # This completely eliminates the gaps between panels
      panel.spacing = unit(0.1, "lines"), 
      
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(10, 10, 10, 10, "pt")
    )
  
  # Save the single plot
  ggsave(file.path(map_output_dir, paste0(sp, "_scales.png")), 
         plot = final_scales, width = 11, height = 30, dpi = 240)

  # --- MEMORY CLEANUP ---
  # Explicitly remove massive plotting dataframes and ggplot objects
  rm(final_psi_df, final_scales, grid_p, final, obs_plot, psi_plots, bg_df, pts_df)
  
  # Force R's Garbage Collector to release the RAM back to the Mac OS immediately
  gc()
  
}

cat("Maps generated.\n")