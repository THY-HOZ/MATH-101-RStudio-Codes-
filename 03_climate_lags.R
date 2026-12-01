# ==============================================================================
# 03_climate_lags.R — Objective 3: Climate Lag Analysis & Best-Lag Selection
# ==============================================================================
library(MASS)       # Load MASS before tidyverse so dplyr::select isn't masked
library(tidyverse)
library(car)

# 1. Load master monthly panel (13,932 rows)
panel <- readRDS("outputs/panel_monthly.rds") %>%
  mutate(
    pop_density_k = pop_density / 1000, # Per 1,000 persons/km2 (cleaner scaling)
    year_f        = factor(year),
    season        = factor(if_else(month %in% 6:11, "Wet", "Dry")) # Jun–Nov rainy season
  )

# Helper: extract standardized VIF (handles both numeric vars & factor GVIF)
get_vif_vec <- function(model) {
  v <- car::vif(model)
  if (is.matrix(v)) {
    out <- (v[, "GVIF^(1/(2*Df))"])^2
    names(out) <- rownames(v)
    return(out)
  }
  return(v)
}

# 2. Exploratory Cross-Correlation (Lags 0–3 months on city-wide monthly totals)
city_monthly <- panel %>%
  group_by(year, month, date) %>%
  summarise(
    total_cases = sum(cases),
    across(matches("^(temp|hum|rain)_lag[0-3]$"), first),
    .groups = "drop"
  ) %>%
  arrange(date)

lag_vars <- c(paste0("temp_lag", 0:3), paste0("hum_lag", 0:3), paste0("rain_lag", 0:3))

tbl_ccf <- map_dfr(lag_vars, function(v) {
  ct <- cor.test(city_monthly$total_cases, city_monthly[[v]])
  tibble(
    variable = case_when(
      str_starts(v, "temp") ~ "Temperature (°C)",
      str_starts(v, "hum")  ~ "Relative Humidity (%)",
      str_starts(v, "rain") ~ "Rainfall (mm)"
    ),
    lag_month = as.integer(str_extract(v, "[0-3]$")),
    r         = round(as.numeric(ct$estimate), 4),
    p_value   = round(as.numeric(ct$p.value), 4)
  )
})

cat("\n--- Exploratory Cross-Correlations (City-Wide Monthly Cases vs. Weather) ---\n")
print(tbl_ccf)
write_csv(tbl_ccf, "outputs/tables/table6_climate_ccf.csv")

# Plot 5: 3-Panel Climate Lag Cross-Correlation Plot
sig_bound <- 1.96 / sqrt(nrow(city_monthly))

p_ccf <- ggplot(tbl_ccf, aes(x = factor(lag_month), y = r, fill = abs(r) > sig_bound)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = c(-sig_bound, sig_bound), linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", r), vjust = ifelse(r >= 0, -0.4, 1.3)), size = 3.3) +
  facet_wrap(~ variable, nrow = 1) +
  scale_fill_manual(values = c("FALSE" = "#bdbdbd", "TRUE" = "#2b8cbe"),
                    labels = c("Not Sig.", "p < 0.05"), name = "Significance") +
  ylim(min(tbl_ccf$r, -sig_bound) - 0.12, max(tbl_ccf$r, sig_bound) + 0.12) +
  labs(
    title = "Cross-Correlation Between Monthly Dengue Cases and Lagged Weather",
    subtitle = "Baguio City, 2017–2025 (Dashed lines = 95% significance bounds)",
    x = "Lag (Months)",
    y = "Pearson Correlation (r)"
  ) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

ggsave("outputs/plots/fig5_climate_ccf_lags.png", p_ccf, width = 9.5, height = 4.2, dpi = 300)

# 3. Single-Variable Lag Screening in Baseline Negative Binomial Model
cat("\nRunning single-variable NB lag screening (12 models)...\n")
tbl_single <- map_dfr(lag_vars, function(v) {
  fml <- as.formula(paste("cases ~ pop_density_k +", v, "+ year_f + season + offset(log_pop)"))
  fit <- glm.nb(fml, data = panel)
  sm  <- summary(fit)$coefficients
  tibble(
    predictor = v,
    beta      = round(sm[v, "Estimate"], 5),
    irr       = round(exp(sm[v, "Estimate"]), 4),
    p_value   = signif(sm[v, "Pr(>|z|)"], 3),
    aic       = round(AIC(fit), 2)
  )
}) %>%
  mutate(group = str_extract(predictor, "^[a-z]+")) %>%
  arrange(group, aic)

cat("\n--- Single-Lag NB Screening (Lower AIC = Better Fit) ---\n")
print(tbl_single)
write_csv(tbl_single, "outputs/tables/table7_single_lag_screening.csv")

# 4. Joint Lag Selection (all 4x4x4 = 64 combos; takes ~20-30 seconds)
cat("\nEvaluating all 64 joint (Temp, Humidity, Rainfall) lag combinations...\n")
grid_lags <- expand_grid(
  temp_var = paste0("temp_lag", 0:3),
  hum_var  = paste0("hum_lag",  0:3),
  rain_var = paste0("rain_lag", 0:3)
)

joint_res <- pmap_dfr(grid_lags, function(temp_var, hum_var, rain_var) {
  fml <- as.formula(paste(
    "cases ~ pop_density_k +", temp_var, "+", hum_var, "+", rain_var,
    "+ year_f + season + offset(log_pop)"
  ))
  fit <- tryCatch(suppressWarnings(glm.nb(fml, data = panel)), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  vifs <- get_vif_vec(fit)
  tibble(
    temp_var  = temp_var,
    hum_var   = hum_var,
    rain_var  = rain_var,
    aic       = round(AIC(fit), 2),
    max_vif   = round(max(vifs), 2),
    vif_ok    = max(vifs) < 5,
    converged = isTRUE(fit$converged)
  )
}) %>%
  arrange(desc(vif_ok), aic)

cat("\n--- Top 10 Joint Lag Combinations (VIF < 5 prioritized, ranked by AIC) ---\n")
print(head(joint_res, 10))
write_csv(joint_res, "outputs/tables/table8_joint_lag_selection.csv")

# Inspect VIF breakdown of the #1 selected combination
best <- joint_res %>% slice(1)
best_fml <- as.formula(paste(
  "cases ~ pop_density_k +", best$temp_var, "+", best$hum_var, "+", best$rain_var,
  "+ year_f + season + offset(log_pop)"
))
best_fit <- glm.nb(best_fml, data = panel)

cat("\n--- Selected Best Lag Setup ---\n")
print(best)
cat("\n--- VIF Breakdown for Selected Model ---\n")
print(round(get_vif_vec(best_fit), 3))

saveRDS(
  list(temp_var = best$temp_var, hum_var = best$hum_var, rain_var = best$rain_var),
  "outputs/selected_lags.rds"
)
cat("\nDONE! Best lags saved to outputs/selected_lags.rds\n")