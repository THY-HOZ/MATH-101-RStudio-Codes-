# ==============================================================================
# 05_mixed_gwnbr.R — Objective 5: Repaired Mixed GWNBR (Audit Fixes C1,C3,C4,C7,H5)
# ==============================================================================
library(MASS)       # Load MASS before tidyverse so dplyr::select isn't masked
library(tidyverse)
library(sf)
library(spdep)

# 1. Load panel, selected lags, clean shapefile, & spatial weights
panel_raw  <- readRDS("outputs/panel_monthly.rds")
lags       <- readRDS("outputs/selected_lags.rds")
baguio_map <- readRDS("outputs/baguio_map_clean.rds") %>% arrange(brgy_code)
sw         <- readRDS("outputs/spatial_weights.rds")

# Prepare aligned AR panel (N = 13,803) with CENTERED continuous predictors (C3, H5)
panel <- panel_raw %>%
  arrange(brgy_code, year, month) %>%
  group_by(brgy_code) %>%
  mutate(log_cases_lag1 = log1p(lag(cases, 1))) %>%
  ungroup() %>%
  dplyr::filter(!is.na(log_cases_lag1)) %>%
  mutate(
    pop_density_k  = pop_density / 1000,
    pop_density_kc = pop_density_k - mean(pop_density_k),
    temp_c         = .data[[lags$temp_var]] - mean(.data[[lags$temp_var]]),
    hum_c          = .data[[lags$hum_var]]  - mean(.data[[lags$hum_var]]),
    rain_c         = .data[[lags$rain_var]] - mean(.data[[lags$rain_var]]),
    ar_c           = log_cases_lag1 - mean(log_cases_lag1),
    year_f         = factor(year),
    season         = factor(if_else(month %in% 6:11, "Wet", "Dry")),
    brgy_id        = match(brgy_code, baguio_map$brgy_code)
  )

stopifnot(!any(is.na(panel$brgy_id)))
N_brgy <- nrow(baguio_map) # 129

# Unified centered AR formula (identical fit to uncentered, far better backfitting)
fml_ar <- cases ~ pop_density_kc + temp_c + hum_c + rain_c + year_f + season + ar_c + offset(log_pop)

X_all          <- model.matrix(fml_ar, data = panel)
glob_cols_full <- setdiff(colnames(X_all), c("(Intercept)", "pop_density_kc"))
glob_cols_nest <- setdiff(colnames(X_all), "(Intercept)")
X_glob_full    <- X_all[, glob_cols_full, drop = FALSE]
X_glob_nest    <- X_all[, glob_cols_nest, drop = FALSE]

# Fit Global Poisson (+AR) & Global NBR (+AR) baselines on identical N = 13,803
m_pois_ar <- glm(fml_ar, family = poisson(link = "log"), data = panel)
m_nb_ar   <- glm.nb(fml_ar, data = panel)

theta_init <- m_nb_ar$theta
beta_init  <- coef(m_nb_ar)[glob_cols_full]

# 2. Euclidean Distance Matrix Between the 129 Barangay Centroids (UTM Zone 51N)
centroids <- st_coordinates(st_centroid(baguio_map))
dist_mat  <- as.matrix(dist(centroids, method = "euclidean"))

# Adaptive bisquare weights — IDENTICAL radius h_i for both final fit and LOO CV (Fixes C4)
get_bisquare_w <- function(i, k, leave_one_out = FALSE) {
  d_i <- dist_mat[i, ]
  ord <- order(d_i) # ord[1] is focal barangay i (d = 0)
  h_i <- if (k < N_brgy) d_i[ord[k + 1]] else max(d_i) * 1.001
  w   <- ifelse(d_i < h_i, (1 - (d_i / h_i)^2)^2, 0)
  if (leave_one_out) w[i] <- 0
  return(w)
}

rows_by_brgy <- split(seq_len(nrow(panel)), panel$brgy_id)

# 3. Bandwidth Selection via Leave-One-Barangay-Out CV (Aligned Kernel, Fixes C4)
cat("Running aligned leave-one-barangay-out CV across candidate bandwidths k...\n")
k_grid     <- c(20, 25, 30, 35, 40, 50, 60, 75, 90, 110)
eta_glob_0 <- as.numeric(X_glob_full %*% beta_init)
nb_fam_0   <- MASS::negative.binomial(theta = theta_init)

cv_results <- map_dfr(k_grid, function(k) {
  sse <- 0
  for (i in seq_len(N_brgy)) {
    w_brgy <- get_bisquare_w(i, k, leave_one_out = TRUE)
    nbrs   <- which(w_brgy > 0)
    idx_tr <- unlist(rows_by_brgy[nbrs], use.names = FALSE)
    w_tr   <- rep(w_brgy[nbrs], lengths(rows_by_brgy[nbrs]))
    
    df_tr <- data.frame(
      y   = panel$cases[idx_tr],
      d   = panel$pop_density_kc[idx_tr],
      off = panel$log_pop[idx_tr] + eta_glob_0[idx_tr]
    )
    
    fit_i <- suppressWarnings(
      glm(y ~ d + offset(off), data = df_tr, weights = w_tr, family = nb_fam_0)
    )
    b_i    <- coef(fit_i)
    idx_te <- rows_by_brgy[[i]]
    mu_hat <- exp(panel$log_pop[idx_te] + eta_glob_0[idx_te] +
                    b_i[1] + b_i[2] * panel$pop_density_kc[idx_te])
    sse <- sse + sum((panel$cases[idx_te] - mu_hat)^2)
  }
  cat(sprintf("  k = %3d nearest barangays | CV SSE = %.2f\n", k, sse))
  tibble(k_neighbors = k, cv_sse = sse)
})

best_k <- cv_results %>% slice_min(cv_sse, n = 1, with_ties = FALSE) %>% pull(k_neighbors)
cat("\nOptimal Bandwidth selected by CV (lower-bounded at k = 20): k =", best_k, "\n")
write_csv(cv_results %>% mutate(cv_sse = round(cv_sse, 2)), "outputs/tables/table11_gwnbr_bw_cv.csv")

# Plot 8: Cross-Validation Curve
p_cv <- ggplot(cv_results, aes(x = k_neighbors, y = cv_sse)) +
  geom_line(color = "#2b8cbe", linewidth = 0.9) +
  geom_point(size = 2.8, color = "#08519c") +
  geom_vline(xintercept = best_k, linetype = "dashed", color = "#cb181d") +
  annotate("text", x = best_k, y = max(cv_results$cv_sse),
           label = paste0("Selected k = ", best_k), hjust = -0.15, vjust = 1.2,
           color = "#cb181d", fontface = "bold", size = 3.8) +
  labs(
    title = "Mixed GWNBR Bandwidth Selection via Cross-Validation",
    subtitle = "Adaptive Bisquare Kernel (Aligned Leave-One-Barangay-Out CV)",
    x = "Bandwidth k (Nearest Neighboring Barangays)",
    y = "Cross-Validation Sum of Squared Errors (CV)"
  ) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

ggsave("outputs/plots/fig8_gwnbr_cv_curve.png", p_cv, width = 7.5, height = 4.2, dpi = 300)

# Helper: Backfitting Engine (supports both Nested Local-Intercept & Full Mixed GWNBR)
fit_mixed_gwnbr <- function(k, local_density = TRUE, max_iter = 25, tol = 1e-4) {
  X_g_raw   <- if (local_density) X_glob_full else X_glob_nest
  g_cols    <- if (local_density) glob_cols_full else glob_cols_nest
  X_g       <- scale(X_g_raw, center = TRUE, scale = FALSE)
  beta_cur  <- coef(m_nb_ar)[g_cols]
  theta_cur <- m_nb_ar$theta
  
  b0_cur <- rep(coef(m_nb_ar)["(Intercept)"] + sum(colMeans(X_g_raw) * beta_cur), N_brgy)
  b1_cur <- rep(if (local_density) coef(m_nb_ar)["pop_density_kc"] else 0, N_brgy)
  converged <- FALSE
  
  for (iter in seq_len(max_iter)) {
    eta_glob <- as.numeric(X_g %*% beta_cur)
    nb_fam   <- MASS::negative.binomial(theta = theta_cur)
    b0_new   <- numeric(N_brgy)
    b1_new   <- numeric(N_brgy)
    
    # Step A: Local weighted NB fits
    for (i in seq_len(N_brgy)) {
      w_brgy <- get_bisquare_w(i, k, leave_one_out = FALSE)
      nbrs   <- which(w_brgy > 0)
      idx_tr <- unlist(rows_by_brgy[nbrs], use.names = FALSE)
      w_tr   <- rep(w_brgy[nbrs], lengths(rows_by_brgy[nbrs]))
      
      df_tr <- data.frame(
        y   = panel$cases[idx_tr],
        d   = panel$pop_density_kc[idx_tr],
        off = panel$log_pop[idx_tr] + eta_glob[idx_tr]
      )
      fit_i <- suppressWarnings(
        if (local_density) glm(y ~ d + offset(off), data = df_tr, weights = w_tr, family = nb_fam)
        else               glm(y ~ 1 + offset(off), data = df_tr, weights = w_tr, family = nb_fam)
      )
      cf <- coef(fit_i)
      b0_new[i] <- cf[1]
      b1_new[i] <- if (local_density) cf[2] else 0
    }
    
    # Step B: Global update holding local surface fixed
    eta_loc <- b0_new[panel$brgy_id] + b1_new[panel$brgy_id] * panel$pop_density_kc
    df_glob <- as.data.frame(X_g)
    df_glob$cases     <- panel$cases
    df_glob$off_local <- panel$log_pop + eta_loc
    
    fml_g <- as.formula(paste(
      "cases ~ 0 +", paste(paste0("`", g_cols, "`"), collapse = " + "), "+ offset(off_local)"
    ))
    fit_g <- suppressWarnings(glm.nb(fml_g, data = df_glob, init.theta = theta_cur))
    beta_new  <- coef(fit_g); names(beta_new) <- g_cols
    theta_new <- fit_g$theta
    
    diff_glob <- max(abs(beta_new - beta_cur))
    diff_loc  <- max(abs(c(b0_new - b0_cur, b1_new - b1_cur)))
    cat(sprintf("  Iter %2d | theta = %.4f | max d_glob = %.6f | max d_loc = %.6f\n",
                iter, theta_new, diff_glob, diff_loc))
    
    beta_cur  <- beta_new
    theta_cur <- theta_new
    b0_cur    <- b0_new
    b1_cur    <- b1_new
    
    if (diff_glob < tol && diff_loc < tol) {
      converged <- TRUE
      break
    }
  }
  
  # Final synchronized local refit using final beta_cur & theta_cur (Fixes C3)
  eta_glob <- as.numeric(X_g %*% beta_cur)
  nb_fam   <- MASS::negative.binomial(theta = theta_cur)
  for (i in seq_len(N_brgy)) {
    w_brgy <- get_bisquare_w(i, k, leave_one_out = FALSE)
    nbrs   <- which(w_brgy > 0)
    idx_tr <- unlist(rows_by_brgy[nbrs], use.names = FALSE)
    w_tr   <- rep(w_brgy[nbrs], lengths(rows_by_brgy[nbrs]))
    df_tr  <- data.frame(y = panel$cases[idx_tr], d = panel$pop_density_kc[idx_tr],
                         off = panel$log_pop[idx_tr] + eta_glob[idx_tr])
    fit_i  <- suppressWarnings(
      if (local_density) glm(y ~ d + offset(off), data = df_tr, weights = w_tr, family = nb_fam)
      else               glm(y ~ 1 + offset(off), data = df_tr, weights = w_tr, family = nb_fam)
    )
    cf <- coef(fit_i)
    b0_cur[i] <- cf[1]
    b1_cur[i] <- if (local_density) cf[2] else 0
  }
  
  # Predictions, LogLik, ENP, AIC, Pearson Dispersion
  eta_loc <- b0_cur[panel$brgy_id] + b1_cur[panel$brgy_id] * panel$pop_density_kc
  mu_hat  <- exp(panel$log_pop + eta_loc + eta_glob)
  ll      <- sum(dnbinom(panel$cases, size = theta_cur, mu = mu_hat, log = TRUE))
  
  enp_loc <- 0
  for (i in seq_len(N_brgy)) {
    w_brgy <- get_bisquare_w(i, k, leave_one_out = FALSE)
    nbrs   <- which(w_brgy > 0)
    idx_tr <- unlist(rows_by_brgy[nbrs], use.names = FALSE)
    w_tr   <- rep(w_brgy[nbrs], lengths(rows_by_brgy[nbrs]))
    X_loc  <- if (local_density) cbind(1, panel$pop_density_kc[idx_tr]) else matrix(1, length(idx_tr), 1)
    mu_tr  <- mu_hat[idx_tr]
    W_all  <- w_tr * (mu_tr / (1 + mu_tr / theta_cur))
    XtWX   <- crossprod(X_loc, X_loc * W_all)
    is_i   <- panel$brgy_id[idx_tr] == i
    X_ii   <- X_loc[is_i, , drop = FALSE]
    XtWX_i <- crossprod(X_ii, X_ii * W_all[is_i])
    enp_loc <- enp_loc + sum(diag(solve(XtWX, XtWX_i)))
  }
  
  k_eff <- enp_loc + length(g_cols) + 1
  aic   <- 2 * k_eff - 2 * ll
  res_p <- (panel$cases - mu_hat) / sqrt(mu_hat + (mu_hat^2) / theta_cur)
  disp  <- sum(res_p^2) / (nrow(panel) - k_eff)
  
  list(converged = converged, beta_glob = beta_cur, theta = theta_cur,
       b0 = b0_cur, b1 = b1_cur, fit_g = fit_g, g_cols = g_cols,
       mu = mu_hat, ll = ll, enp_loc = enp_loc, k_eff = k_eff,
       aic = aic, res_p = res_p, disp = disp)
}

# 4. Fit Nested (Local Intercept Only) & Full Mixed GWNBR (Fixes C7)
cat("\nFitting Nested Mixed GWNBR (Local Intercept + Global Density, k =", best_k, ")...\n")
res_nest <- fit_mixed_gwnbr(best_k, local_density = FALSE)

cat("\nFitting Full Mixed GWNBR (Local Intercept + Local Density, k =", best_k, ")...\n")
res_full <- fit_mixed_gwnbr(best_k, local_density = TRUE)

# 5. Residual Moran's I & Final 4-Model Comparison Table (N = 13,803)
res_pois_ar <- residuals(m_pois_ar, type = "pearson")
res_nb_ar   <- residuals(m_nb_ar,   type = "pearson")

brgy_res_all <- tibble(brgy_code = sw$brgy_code) %>%
  left_join(
    panel %>%
      mutate(rp = res_pois_ar, rnb = res_nb_ar, rnest = res_nest$res_p, rfull = res_full$res_p) %>%
      group_by(brgy_code) %>%
      summarise(mp = mean(rp), mnb = mean(rnb), mnest = mean(rnest), mfull = mean(rfull), .groups = "drop"),
    by = "brgy_code"
  )

set.seed(123)
mi_p    <- moran.mc(brgy_res_all$mp,    sw$lw, nsim = 999, alternative = "two.sided")
mi_nb   <- moran.mc(brgy_res_all$mnb,   sw$lw, nsim = 999, alternative = "two.sided")
mi_nest <- moran.mc(brgy_res_all$mnest, sw$lw, nsim = 999, alternative = "two.sided")
mi_full <- moran.mc(brgy_res_all$mfull, sw$lw, nsim = 999, alternative = "two.sided")

tbl_final_compare <- tibble(
  Model = c(
    "Global Poisson (+AR)",
    "Global NBR (+AR)",
    paste0("Mixed GWNBR: Local Intercept Only (k=", best_k, ")"),
    paste0("Mixed GWNBR: Local Intercept + Density (k=", best_k, ")")
  ),
  LogLik = round(c(as.numeric(logLik(m_pois_ar)), as.numeric(logLik(m_nb_ar)), res_nest$ll, res_full$ll), 2),
  Effective_K = round(c(length(coef(m_pois_ar)), length(coef(m_nb_ar)) + 1, res_nest$k_eff, res_full$k_eff), 2),
  AIC = round(c(AIC(m_pois_ar), AIC(m_nb_ar), res_nest$aic, res_full$aic), 2),
  Delta_AIC_vs_GNBR = round(c(AIC(m_pois_ar) - AIC(m_nb_ar), 0, res_nest$aic - AIC(m_nb_ar), res_full$aic - AIC(m_nb_ar)), 2),
  Pearson_Dispersion = round(c(sum(res_pois_ar^2) / df.residual(m_pois_ar),
                               sum(res_nb_ar^2)   / df.residual(m_nb_ar),
                               res_nest$disp, res_full$disp), 3),
  Theta_NB = c(NA, round(m_nb_ar$theta, 4), round(res_nest$theta, 4), round(res_full$theta, 4)),
  Resid_Morans_I = round(c(as.numeric(mi_p$statistic), as.numeric(mi_nb$statistic),
                           as.numeric(mi_nest$statistic), as.numeric(mi_full$statistic)), 4),
  Resid_Morans_p = round(c(as.numeric(mi_p$p.value), as.numeric(mi_nb$p.value),
                           as.numeric(mi_nest$p.value), as.numeric(mi_full$p.value)), 4)
)

cat("\n=== FINAL 4-MODEL COMPARISON (N = 13,803 Barangay-Months) ===\n")
print(tbl_final_compare)
write_csv(tbl_final_compare, "outputs/tables/table12_global_vs_gwnbr.csv")

# 6. Exploratory Local Parameter Distribution (No invalid local p-values, Fixes C1)
local_df <- baguio_map %>%
  st_drop_geometry() %>%
  dplyr::select(brgy_code, barangay, area_km2) %>%
  mutate(
    beta0_centered = res_full$b0,
    beta1_dens     = res_full$b1,
    irr1_dens      = exp(res_full$b1)
  )

tbl_local_summary <- tibble(
  Local_Parameter = c("Local Baseline Intercept b0(u,v) [Centered]", "Local Pop. Density b1(u,v) [per 1k/km2]"),
  Min          = round(c(min(local_df$beta0_centered),            min(local_df$beta1_dens)), 4),
  Q1           = round(c(quantile(local_df$beta0_centered, 0.25), quantile(local_df$beta1_dens, 0.25)), 4),
  Median       = round(c(median(local_df$beta0_centered),         median(local_df$beta1_dens)), 4),
  Mean         = round(c(mean(local_df$beta0_centered),           mean(local_df$beta1_dens)), 4),
  Q3           = round(c(quantile(local_df$beta0_centered, 0.75), quantile(local_df$beta1_dens, 0.75)), 4),
  Max          = round(c(max(local_df$beta0_centered),            max(local_df$beta1_dens)), 4),
  Pct_Positive = round(100 * c(mean(local_df$beta0_centered > 0), mean(local_df$beta1_dens > 0)), 1)
)

cat("\n=== MIXED GWNBR EXPLORATORY LOCAL PARAMETER DISTRIBUTION (129 Barangays) ===\n")
print(tbl_local_summary)
write_csv(tbl_local_summary, "outputs/tables/table13_gwnbr_local_summary.csv")
write_csv(local_df,          "outputs/tables/table13b_gwnbr_by_barangay.csv")

# Global Coefficients from Full Mixed GWNBR (Point Estimates & IRR)
tbl_gwnbr_glob <- tibble(
  Term     = res_full$g_cols,
  Estimate = round(res_full$beta_glob, 5),
  IRR      = round(exp(res_full$beta_glob), 4)
)
cat("\n=== MIXED GWNBR GLOBAL (CITY-WIDE) POINT ESTIMATES ===\n")
print(tbl_gwnbr_glob, n = 20)
write_csv(tbl_gwnbr_glob, "outputs/tables/table14_gwnbr_global_coefs.csv")

# 7. Export Exploratory Maps (No invalid significance borders, Fixes C1 & H5)
map_gwnbr <- baguio_map %>%
  dplyr::select(brgy_code, geometry) %>%
  left_join(local_df, by = "brgy_code")

p_b0 <- ggplot(map_gwnbr) +
  geom_sf(aes(fill = beta0_centered), color = "gray35", linewidth = 0.15) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = expression(hat(beta)[0](u[i], v[i]))) +
  labs(
    title = "Mixed GWNBR: Local Baseline Log-Rate (Centered)",
    subtitle = paste0("At Mean Density & Weather across 129 Barangays (k = ", best_k, ")")
  ) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, margin = margin(b = 6)))

ggsave("outputs/plots/fig7a_gwnbr_local_intercept.png", p_b0, width = 6.5, height = 5.5, dpi = 300)

p_b1 <- ggplot(map_gwnbr) +
  geom_sf(aes(fill = beta1_dens), color = "gray35", linewidth = 0.15) +
  scale_fill_gradient2(
    low = "#2c7bb6", mid = "#ffffbf", high = "#d7191c", midpoint = 0,
    name = expression(hat(beta)[1](u[i], v[i]))
  ) +
  labs(
    title = "Mixed GWNBR: Exploratory Local Effect of Population Density",
    subtitle = paste0("Change in Log-Rate per 1,000 persons/km² (k = ", best_k, "; Exploratory Surface)")
  ) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, margin = margin(b = 6)))

ggsave("outputs/plots/fig7b_gwnbr_local_density.png", p_b1, width = 6.5, height = 5.5, dpi = 300)

saveRDS(
  list(best_k = best_k, cv_results = cv_results, tbl_final_compare = tbl_final_compare,
       tbl_local_summary = tbl_local_summary, tbl_gwnbr_glob = tbl_gwnbr_glob,
       local_df = local_df, converged_nest = res_nest$converged, converged_full = res_full$converged),
  "outputs/mixed_gwnbr_results.rds"
)

cat("\nSTEP 4 COMPLETE! Repaired Mixed GWNBR tables & exploratory maps saved in outputs/.\n")