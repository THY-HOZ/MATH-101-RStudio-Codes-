# ==============================================================================
# 02_morans_i_maps.R — Objective 2: Global & Local Moran's I + Maps (2017–2025)
# ==============================================================================
library(tidyverse)
library(sf)
library(spdep)

# 1. Load clean map & annual panel
baguio_map   <- readRDS("outputs/baguio_map_clean.rds") %>% arrange(brgy_code)
panel_annual <- readRDS("outputs/panel_annual.rds")

# 2. Construct Queen's Contiguity Weights Matrix (with k=4 fallback if isolated)
nb_queen <- poly2nb(baguio_map, queen = TRUE)
isolated <- which(card(nb_queen) == 0)

if (length(isolated) > 0) {
  cat("Isolated barangays found:", length(isolated), "— applying k=4 KNN fallback.\n")
  coords <- st_coordinates(st_centroid(baguio_map))
  nb_knn <- knn2nb(knearneigh(coords, k = 4))
  for (idx in isolated) {
    nb_queen[[idx]] <- nb_knn[[idx]]
  }
} else {
  cat("Queen's contiguity built cleanly: 0 isolated barangays.\n")
}

lw <- nb2listw(nb_queen, style = "W", zero.policy = FALSE)
saveRDS(list(nb = nb_queen, lw = lw, brgy_code = baguio_map$brgy_code),
        "outputs/spatial_weights.rds")

# 3. Run Global & Local Moran's I separately for each year (2017–2025)
set.seed(123) # Reproducible 999-permutation p-values
years <- 2017:2025

global_results <- list()
lisa_all       <- list()

for (yr in years) {
  df_yr <- baguio_map %>%
    st_drop_geometry() %>%
    select(brgy_code, barangay) %>%
    left_join(
      panel_annual %>% filter(year == yr) %>% select(brgy_code, annual_cases, dir_10k),
      by = "brgy_code"
    )
  
  x <- df_yr$dir_10k
  
  # Global Moran's I (999 permutations, two-sided)
  gm <- moran.mc(x, lw, nsim = 999, alternative = "two.sided")
  
  # Local Moran's I (999 permutations, two-sided)
  lm_res <- localmoran_perm(x, lw, nsim = 999, alternative = "two.sided")
  p_col  <- grep("Sim", colnames(lm_res))[1]
  p_val  <- lm_res[, p_col]
  
  z     <- x - mean(x)
  lag_z <- lag.listw(lw, z)
  
  cluster <- case_when(
    p_val >= 0.05      ~ "Not Significant",
    z > 0  & lag_z > 0 ~ "High-High",
    z < 0  & lag_z < 0 ~ "Low-Low",
    z > 0  & lag_z < 0 ~ "High-Low",
    z < 0  & lag_z > 0 ~ "Low-High",
    TRUE               ~ "Not Significant"
  )
  
  lisa_yr <- df_yr %>%
    mutate(
      year    = yr,
      local_i = as.numeric(lm_res[, 1]),
      p_value = as.numeric(p_val),
      cluster = factor(cluster, levels = c("High-High", "Low-Low", "High-Low", "Low-High", "Not Significant"))
    )
  
  lisa_all[[as.character(yr)]] <- lisa_yr
  
  global_results[[as.character(yr)]] <- tibble(
    year     = yr,
    morans_i = round(as.numeric(gm$statistic), 4),
    p_value  = round(as.numeric(gm$p.value), 4),
    sig_05   = if_else(gm$p.value < 0.05, "Significant", "Not Significant"),
    n_HH     = sum(cluster == "High-High"),
    n_LL     = sum(cluster == "Low-Low"),
    n_HL     = sum(cluster == "High-Low"),
    n_LH     = sum(cluster == "Low-High")
  )
}

tbl_global <- bind_rows(global_results)
lisa_df    <- bind_rows(lisa_all)

print(tbl_global)
write_csv(tbl_global, "outputs/tables/table4_global_morans_i.csv")

# Persistent High-High (Hotspot) barangays across 2017–2025
tbl_hotspots <- lisa_df %>%
  filter(cluster == "High-High") %>%
  group_by(barangay) %>%
  summarise(
    hotspot_years = n(),
    years_list    = paste(year, collapse = ", "),
    mean_dir_10k  = round(mean(dir_10k), 2),
    .groups       = "drop"
  ) %>%
  arrange(desc(hotspot_years), desc(mean_dir_10k))

cat("\nTop Persistent High-High Hotspot Barangays (2017–2025):\n")
print(head(tbl_hotspots, 15))
write_csv(tbl_hotspots, "outputs/tables/table5_persistent_hotspots.csv")
saveRDS(lisa_df, "outputs/lisa_results_2017_2025.rds")

# 4. Plot 3: Annual Dengue Incidence Rate (DIR per 10,000) Choropleth Maps (3x3)
map_panel <- baguio_map %>%
  select(brgy_code, geometry) %>%
  left_join(lisa_df, by = "brgy_code")

p_dir <- ggplot(map_panel) +
  geom_sf(aes(fill = dir_10k), color = "gray40", linewidth = 0.1) +
  facet_wrap(~ year, ncol = 3) +
  scale_fill_viridis_c(
    option = "inferno",
    direction = -1,
    trans = "sqrt",
    name = "Annual DIR\n(per 10,000)"
  ) +
  labs(
    title = "Annual Dengue Incidence Rate (per 10,000 Population) by Barangay",
    subtitle = "Baguio City, 2017–2025 (Square-root color scale)"
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5),
    plot.subtitle   = element_text(hjust = 0.5, margin = margin(b = 8)),
    strip.text      = element_text(face = "bold", size = 10),
    legend.position = "right"
  )

ggsave("outputs/plots/fig3_annual_dir_maps_2017_2025.png", p_dir, width = 10, height = 9, dpi = 300)

# 5. Plot 4: Local Moran's I (LISA) Cluster Maps (3x3)
lisa_colors <- c(
  "High-High"       = "#d7191c",
  "Low-Low"         = "#2c7bb6",
  "High-Low"        = "#fdae61",
  "Low-High"        = "#abd9e9",
  "Not Significant" = "#efefef"
)

p_lisa <- ggplot(map_panel) +
  geom_sf(aes(fill = cluster), color = "gray40", linewidth = 0.1) +
  facet_wrap(~ year, ncol = 3) +
  scale_fill_manual(values = lisa_colors, name = "LISA Cluster\n(p < 0.05)", drop = FALSE) +
  labs(
    title = "Local Moran's I (LISA) Spatial Clusters of Annual Dengue Incidence",
    subtitle = "Baguio City, 2017–2025 (Queen's Contiguity, 999 Permutations)"
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5),
    plot.subtitle   = element_text(hjust = 0.5, margin = margin(b = 8)),
    strip.text      = element_text(face = "bold", size = 10),
    legend.position = "right"
  )

ggsave("outputs/plots/fig4_lisa_cluster_maps_2017_2025.png", p_lisa, width = 10, height = 9, dpi = 300)
cat("\nDONE! Moran's I tables and maps saved in outputs/.\n")