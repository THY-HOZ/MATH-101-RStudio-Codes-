# ==============================================================================
# 04B_global_robust_and_aligned.R — Two-Way Clustered SEs & City-Wide Check (C2, H10)
# ==============================================================================
library(MASS)
library(tidyverse)
library(sandwich)
library(lmtest)

panel_raw <- readRDS("outputs/panel_monthly.rds")
lags      <- readRDS("outputs/selected_lags.rds")

# 1. Aligned AR Panel (N = 13,803, t >= 2)
panel_ar <- panel_raw %>%
  arrange(brgy_code, year, month) %>%
  group_by(brgy_code) %>%
  mutate(log_cases_lag1 = log1p(lag(cases, 1))) %>%
  ungroup() %>%
  filter(!is.na(log_cases_lag1)) %>%
  mutate(
    pop_density_k = pop_density / 1000,
    year_f        = factor(year),
    season        = factor(if_else(month %in% 6:11, "Wet", "Dry"))
  )

fml_ar <- as.formula(paste(
  "cases ~ pop_density_k +",
  lags$temp_var, "+", lags$hum_var, "+", lags$rain_var,
  "+ year_f + season + log_cases_lag1 + offset(log_pop)"
))

m_nb_ar <- glm.nb(fml_ar, data = panel_ar)

# 2. Two-Way Clustered Standard Errors (by Barangay and Month/time_idx)
vcov_2way <- vcovCL(m_nb_ar, cluster = ~ brgy_code + time_idx, type = "HC0")
ct_2way   <- coeftest(m_nb_ar, vcov. = vcov_2way)

tbl_ar_clustered <- tibble(
  Term       = rownames(ct_2way),
  Estimate   = round(ct_2way[, "Estimate"], 5),
  SE_Naive   = round(summary(m_nb_ar)$coefficients[, "Std. Error"], 5),
  SE_Cluster = round(ct_2way[, "Std. Error"], 5),
  z_Cluster  = round(ct_2way[, "z value"], 3),
  p_Cluster  = signif(ct_2way[, "Pr(>|z|)"], 3),
  IRR        = round(exp(ct_2way[, "Estimate"]), 4),
  CI_Low     = round(exp(ct_2way[, "Estimate"] - 1.96 * ct_2way[, "Std. Error"]), 4),
  CI_High    = round(exp(ct_2way[, "Estimate"] + 1.96 * ct_2way[, "Std. Error"]), 4)
)

cat("\n=== GLOBAL NBR (+AR, N = 13,803) WITH TWO-WAY CLUSTERED SEs ===\n")
print(tbl_ar_clustered, n = 20)
write_csv(tbl_ar_clustered, "outputs/tables/table10b_global_nbr_ar_clustered.csv")

# 3. City-Wide Monthly Check (108 months -> 107 months with lag-1 cases; zero spatial pseudo-replication)
city_df <- panel_raw %>%
  group_by(year, month, time_idx) %>%
  summarise(
    cases    = sum(cases),
    log_pop  = log(sum(population)),
    across(all_of(c(lags$temp_var, lags$hum_var, lags$rain_var)), first),
    .groups  = "drop"
  ) %>%
  arrange(time_idx) %>%
  mutate(
    log_cases_lag1 = log1p(lag(cases, 1)),
    year_f         = factor(year),
    season         = factor(if_else(month %in% 6:11, "Wet", "Dry"))
  ) %>%
  filter(!is.na(log_cases_lag1))

fml_city <- as.formula(paste(
  "cases ~", lags$temp_var, "+", lags$hum_var, "+", lags$rain_var,
  "+ year_f + season + log_cases_lag1 + offset(log_pop)"
))

m_city <- glm.nb(fml_city, data = city_df)
sm_city <- summary(m_city)$coefficients

tbl_city <- tibble(
  Term     = rownames(sm_city),
  Estimate = round(sm_city[, "Estimate"], 5),
  SE       = round(sm_city[, "Std. Error"], 5),
  z_value  = round(sm_city[, "z value"], 3),
  p_value  = signif(sm_city[, "Pr(>|z|)"], 3),
  IRR      = round(exp(sm_city[, "Estimate"]), 4)
)

cat("\n=== CITY-WIDE MONTHLY NB CHECK (N = 107 Months, No Spatial Pseudo-Replication) ===\n")
print(tbl_city, n = 20)
write_csv(tbl_city, "outputs/tables/table10c_citywide_weather_check.csv")
cat("\nDONE! Robust & aligned global tables saved in outputs/tables/.\n")