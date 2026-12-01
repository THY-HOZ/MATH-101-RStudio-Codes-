# ==============================================================================
# 04_global_models.R — Objective 4: Global Poisson vs. Global NBR & Diagnostics
# ==============================================================================
library(MASS)       # Load MASS before tidyverse so dplyr::select isn't masked
library(tidyverse)
library(AER)
library(spdep)

# 1. Load master panel, selected lags, and spatial weights
panel <- readRDS("outputs/panel_monthly.rds") %>%
  arrange(brgy_code, year, month) %>%
  mutate(
    pop_density_k = pop_density / 1000, # Per 1,000 persons/km2
    year_f        = factor(year),
    season        = factor(if_else(month %in% 6:11, "Wet", "Dry"))
  )

lags <- readRDS("outputs/selected_lags.rds")
sw   <- readRDS("outputs/spatial_weights.rds")

cat("Using selected lags:", lags$temp_var, "|", lags$hum_var, "|", lags$rain_var, "\n\n")

# Build unified formula
fml_global <- as.formula(paste(
  "cases ~ pop_density_k +",
  lags$temp_var, "+", lags$hum_var, "+", lags$rain_var,
  "+ year_f + season + offset(log_pop)"
))

# 2. Fit Global Poisson & Global Negative Binomial Models (N = 13,932)
m_pois <- glm(fml_global, family = poisson(link = "log"), data = panel)
m_nb   <- glm.nb(fml_global, data = panel)

# 3. Overdispersion Tests (Pearson dispersion & Cameron-Trivedi equidispersion)
pearson_pois <- sum(residuals(m_pois, type = "pearson")^2) / df.residual(m_pois)
pearson_nb   <- sum(residuals(m_nb,   type = "pearson")^2) / df.residual(m_nb)
disp_test    <- dispersiontest(m_pois, alternative = "greater")

cat("--- Cameron & Trivedi Overdispersion Test (Global Poisson) ---\n")
print(disp_test)

# 4. Observed vs. Expected Zero-Case Barangay-Months
obs_zeros  <- sum(panel$cases == 0)
pois_zeros <- sum(dpois(0, lambda = fitted(m_pois)))
nb_zeros   <- sum(dnbinom(0, size = m_nb$theta, mu = fitted(m_nb)))

# 5. Residual Spatial Autocorrelation (Global Moran's I on mean barangay residuals)
panel <- panel %>%
  mutate(
    res_pois = residuals(m_pois, type = "pearson"),
    res_nb   = residuals(m_nb,   type = "pearson")
  )

brgy_res <- tibble(brgy_code = sw$brgy_code) %>%
  left_join(
    panel %>%
      group_by(brgy_code) %>%
      summarise(
        mean_res_pois = mean(res_pois),
        mean_res_nb   = mean(res_nb),
        .groups = "drop"
      ),
    by = "brgy_code"
  )

set.seed(123)
moran_res_pois <- moran.mc(brgy_res$mean_res_pois, sw$lw, nsim = 999, alternative = "two.sided")
moran_res_nb   <- moran.mc(brgy_res$mean_res_nb,   sw$lw, nsim = 999, alternative = "two.sided")

# 6. Model Comparison Table (Global Poisson vs. Global NBR)
tbl_compare <- tibble(
  Model               = c("Global Poisson", "Global Negative Binomial"),
  LogLik              = round(c(as.numeric(logLik(m_pois)), as.numeric(logLik(m_nb))), 2),
  AIC                 = round(c(AIC(m_pois), AIC(m_nb)), 2),
  BIC                 = round(c(BIC(m_pois), BIC(m_nb)), 2),
  Pearson_Dispersion  = round(c(pearson_pois, pearson_nb), 3),
  Theta_NB            = c(NA, round(m_nb$theta, 4)),
  Obs_Zeros           = c(obs_zeros, obs_zeros),
  Pred_Zeros          = round(c(pois_zeros, nb_zeros), 1),
  Resid_Morans_I      = round(c(as.numeric(moran_res_pois$statistic), as.numeric(moran_res_nb$statistic)), 4),
  Resid_Morans_p      = round(c(as.numeric(moran_res_pois$p.value),   as.numeric(moran_res_nb$p.value)), 4)
)

cat("\n--- Model Comparison: Global Poisson vs. Global NBR ---\n")
print(tbl_compare)
write_csv(tbl_compare, "outputs/tables/table9_global_model_comparison.csv")

# 7. Clean Global NBR Coefficient Table (Estimates, IRR, 95% CI, p-values)
sm_nb <- summary(m_nb)$coefficients
tbl_nb_coef <- tibble(
  Term     = rownames(sm_nb),
  Estimate = round(sm_nb[, "Estimate"], 4),
  SE       = round(sm_nb[, "Std. Error"], 4),
  z_value  = round(sm_nb[, "z value"], 3),
  p_value  = signif(sm_nb[, "Pr(>|z|)"], 3),
  IRR      = round(exp(sm_nb[, "Estimate"]), 4),
  CI_Low   = round(exp(sm_nb[, "Estimate"] - 1.96 * sm_nb[, "Std. Error"]), 4),
  CI_High  = round(exp(sm_nb[, "Estimate"] + 1.96 * sm_nb[, "Std. Error"]), 4)
)

cat("\n--- Global Negative Binomial Regression Coefficients (with IRR) ---\n")
print(tbl_nb_coef, n = 20)
write_csv(tbl_nb_coef, "outputs/tables/table10_global_nbr_coefficients.csv")

# 8. Temporal Residual Diagnostics (City-wide monthly average residuals: ACF & PACF)
ts_res <- panel %>%
  group_by(year, month, date) %>%
  summarise(mean_res_nb = mean(res_nb), .groups = "drop") %>%
  arrange(date)

acf_vals  <- acf(ts_res$mean_res_nb,  lag.max = 12, plot = FALSE)
pacf_vals <- pacf(ts_res$mean_res_nb, lag.max = 12, plot = FALSE)
cat("\nGlobal NBR Monthly Residual Lag-1 ACF:", round(acf_vals$acf[2], 4),
    "| Lag-1 PACF:", round(pacf_vals$acf[1], 4), "\n")

# Save ACF / PACF diagnostic figure
png("outputs/plots/fig6_global_nb_acf_pacf.png", width = 10, height = 4.5, units = "in", res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1.5))
acf(ts_res$mean_res_nb,  lag.max = 18, main = "Global NBR Residual ACF (Monthly)")
pacf(ts_res$mean_res_nb, lag.max = 18, main = "Global NBR Residual PACF (Monthly)")
dev.off()

# 9. Check Adding 1-Month Lagged Cases (AR control) on identical t >= 2 rows (N = 13,803)
panel_ar <- panel %>%
  group_by(brgy_code) %>%
  arrange(year, month, .by_group = TRUE) %>%
  mutate(log_cases_lag1 = log1p(lag(cases, 1))) %>%
  ungroup() %>%
  filter(!is.na(log_cases_lag1))

m_nb_base_t2 <- glm.nb(fml_global, data = panel_ar)
fml_ar       <- update(fml_global, . ~ . + log_cases_lag1)
m_nb_ar      <- glm.nb(fml_ar, data = panel_ar)

ts_res_ar <- panel_ar %>%
  mutate(res_ar = residuals(m_nb_ar, type = "pearson")) %>%
  group_by(year, month, date) %>%
  summarise(mean_res_ar = mean(res_ar), .groups = "drop") %>%
  arrange(date)

acf_ar_lag1 <- acf(ts_res_ar$mean_res_ar, lag.max = 6, plot = FALSE)$acf[2]

cat("\n--- Sensitivity Check: Adding 1-Month Lagged Case Count (N = 13,803) ---\n")
cat("Global NBR (without lag-1 cases) AIC:", round(AIC(m_nb_base_t2), 2), "\n")
cat("Global NBR (+ log1p lag-1 cases) AIC:", round(AIC(m_nb_ar), 2),
    "| Delta AIC:", round(AIC(m_nb_ar) - AIC(m_nb_base_t2), 2), "\n")
cat("AR model lag-1 residual ACF:", round(acf_ar_lag1, 4), "\n")
cat("AR coefficient (log_cases_lag1):",
    round(coef(m_nb_ar)["log_cases_lag1"], 4),
    "| p-value:", signif(summary(m_nb_ar)$coefficients["log_cases_lag1", "Pr(>|z|)"], 3), "\n")

# Save global models for Script 5 (Mixed GWNBR)
saveRDS(
  list(m_pois = m_pois, m_nb = m_nb, m_nb_ar = m_nb_ar,
       fml_global = fml_global, fml_ar = fml_ar,
       tbl_compare = tbl_compare, tbl_nb_coef = tbl_nb_coef),
  "outputs/global_models.rds"
)
cat("\nDONE! Global model results and diagnostics saved in outputs/.\n")