# ==============================================================================
# 01B_merge_and_descriptives.R — Master Panel Merge & Objective 1 Descriptives
# ==============================================================================
library(tidyverse)
library(readxl)
library(sf)

dir.create("outputs/plots", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

# 1. Load the 4 saved datasets
chso_cases   <- readRDS("outputs/chso_cases_clean.rds")
chso_monthly <- readRDS("outputs/chso_monthly_counts.rds")
master_brgy  <- readRDS("outputs/master_129_brgys.rds")
weather_raw  <- readRDS("outputs/weather_monthly_2016_2025.rds")
baguio_map   <- readRDS("outputs/baguio_129_map.rds")
psa_pop      <- readRDS("outputs/psa_pop_2015_2020.rds")

# Helper: normalize barangay names (drops parenthetical aliases & sorts words)
norm_key <- function(x) {
  x %>%
    as.character() %>%
    str_to_upper() %>%
    str_replace_all("Ã‘|Ñ", "N") %>%
    str_remove_all("\\([^)]*\\)") %>%
    str_replace_all("[^A-Z0-9]+", " ") %>%
    str_squish() %>%
    map_chr(~ paste(sort(str_split(.x, " ")[[1]]), collapse = " "))
}

# 2. Link master 129 barangays to shapefile (via last 3 digits of PSGC code)
map_key <- baguio_map %>%
  mutate(code3 = str_sub(as.character(adm4_psgc), -3))

brgy_meta <- master_brgy %>%
  mutate(code3 = str_sub(brgy_code, -3)) %>%
  left_join(
    map_key %>% st_drop_geometry() %>% select(code3, adm4_psgc, adm4_en, area_km2),
    by = "code3"
  ) %>%
  mutate(
    key_chso = norm_key(barangay),
    key_map  = norm_key(adm4_en)
  )

cat("Map polygons matched:", sum(!is.na(brgy_meta$area_km2)), "/ 129\n")

# 3. Link PSA 2015 & 2020 populations to brgy_meta
psa_clean <- psa_pop %>%
  mutate(key_psa = norm_key(brgy_psa))

brgy_joined <- brgy_meta %>%
  left_join(psa_clean, by = c("key_chso" = "key_psa")) %>%
  left_join(
    psa_clean %>% rename(brgy_psa2 = brgy_psa, pop_2020_2 = pop_2020, pop_2015_2 = pop_2015),
    by = c("key_map" = "key_psa")
  ) %>%
  mutate(
    pop_2020 = coalesce(pop_2020, pop_2020_2),
    pop_2015 = coalesce(pop_2015, pop_2015_2)
  ) %>%
  select(brgy_code, adm4_psgc, barangay, area_km2, pop_2015, pop_2020)

unmatched <- brgy_joined %>% filter(is.na(pop_2020) | is.na(pop_2015))
cat("PSA populations matched:", sum(!is.na(brgy_joined$pop_2020)), "/ 129\n")
if (nrow(unmatched) > 0) {
  cat("UNMATCHED BARANGAYS (paste these to Gemini so we fix them):\n")
  print(unmatched %>% select(brgy_code, barangay))
  stop("Stopped so we can fix the unmatched barangay names above.")
}

# Save clean shapefile linked to brgy_code & barangay
baguio_map_clean <- map_key %>%
  left_join(brgy_joined %>% select(brgy_code, adm4_psgc, barangay), by = "adm4_psgc")
saveRDS(baguio_map_clean, "outputs/baguio_map_clean.rds")

# 4. AAGR Population Projections (2017–2025) & Population Density
pop_annual <- brgy_joined %>%
  mutate(aagr = ((pop_2020 / pop_2015)^(1 / 5) - 1) * 100) %>%
  crossing(year = 2017:2025) %>%
  mutate(
    population  = pop_2020 * (1 + aagr / 100)^(year - 2020),
    pop_density = population / area_km2
  ) %>%
  select(brgy_code, barangay, year, area_km2, aagr, population, pop_density)

# 5. Prepare Monthly Weather with 0- to 3-Month Lags (uses Oct–Dec 2016 so 2017 has 0 NAs)
weather_lags <- weather_raw %>%
  arrange(year, month) %>%
  mutate(
    temp_lag0 = temp_c,
    temp_lag1 = lag(temp_c, 1),
    temp_lag2 = lag(temp_c, 2),
    temp_lag3 = lag(temp_c, 3),
    hum_lag0  = humidity,
    hum_lag1  = lag(humidity, 1),
    hum_lag2  = lag(humidity, 2),
    hum_lag3  = lag(humidity, 3),
    rain_lag0 = rainfall_mm,
    rain_lag1 = lag(rainfall_mm, 1),
    rain_lag2 = lag(rainfall_mm, 2),
    rain_lag3 = lag(rainfall_mm, 3)
  ) %>%
  filter(year >= 2017, year <= 2025)

# 6. Build Master Monthly Panel (13,932 rows) & Annual Panel (1,161 rows)
panel_monthly <- chso_monthly %>%
  left_join(pop_annual, by = c("brgy_code", "barangay", "year")) %>%
  left_join(weather_lags, by = c("year", "month")) %>%
  mutate(
    date      = as.Date(sprintf("%d-%02d-01", year, month)),
    log_pop   = log(population),
    time_idx  = (year - 2017L) * 12L + month
  ) %>%
  arrange(barangay, year, month)

panel_annual <- panel_monthly %>%
  group_by(brgy_code, barangay, year, area_km2, population, pop_density) %>%
  summarise(annual_cases = sum(cases), .groups = "drop") %>%
  mutate(dir_10k = (annual_cases / population) * 10000)

stopifnot(nrow(panel_monthly) == 13932, sum(is.na(panel_monthly)) == 0)
stopifnot(nrow(panel_annual)  == 1161,  sum(is.na(panel_annual))  == 0)

saveRDS(panel_monthly, "outputs/panel_monthly.rds")
saveRDS(panel_annual,  "outputs/panel_annual.rds")
cat("SUCCESS! Master monthly (13,932 rows) & annual (1,161 rows) panels saved with 0 NAs.\n\n")

# ==============================================================================
# OBJECTIVE 1: Descriptive Tables & First Two Plots
# ==============================================================================

# Table A: Annual City-Wide Summary
tbl_yearly <- panel_annual %>%
  group_by(year) %>%
  summarise(
    total_cases   = sum(annual_cases),
    total_pop     = round(sum(population)),
    city_dir_10k  = round((sum(annual_cases) / sum(population)) * 10000, 2),
    mean_brgy_dir = round(mean(dir_10k), 2),
    sd_brgy_dir   = round(sd(dir_10k), 2),
    max_brgy_dir  = round(max(dir_10k), 2),
    .groups       = "drop"
  )
print(tbl_yearly)
write_csv(tbl_yearly, "outputs/tables/table1_annual_summary.csv")

# Table B: Overall Variable Summary Statistics
tbl_vars <- tibble(
  Variable = c("Monthly Barangay Cases", "Annual Barangay DIR (per 10,000)",
               "Population Density (persons/km2)", "Mean Temperature (C)",
               "Relative Humidity (%)", "Monthly Rainfall (mm)"),
  Mean   = c(mean(panel_monthly$cases), mean(panel_annual$dir_10k),
             mean(panel_annual$pop_density), mean(weather_lags$temp_c),
             mean(weather_lags$humidity), mean(weather_lags$rainfall_mm)),
  SD     = c(sd(panel_monthly$cases), sd(panel_annual$dir_10k),
             sd(panel_annual$pop_density), sd(weather_lags$temp_c),
             sd(weather_lags$humidity), sd(weather_lags$rainfall_mm)),
  Median = c(median(panel_monthly$cases), median(panel_annual$dir_10k),
             median(panel_annual$pop_density), median(weather_lags$temp_c),
             median(weather_lags$humidity), median(weather_lags$rainfall_mm)),
  Min    = c(min(panel_monthly$cases), min(panel_annual$dir_10k),
             min(panel_annual$pop_density), min(weather_lags$temp_c),
             min(weather_lags$humidity), min(weather_lags$rainfall_mm)),
  Max    = c(max(panel_monthly$cases), max(panel_annual$dir_10k),
             max(panel_annual$pop_density), max(weather_lags$temp_c),
             max(weather_lags$humidity), max(weather_lags$rainfall_mm))
) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))
print(tbl_vars)
write_csv(tbl_vars, "outputs/tables/table2_descriptive_stats.csv")

# Table C: Age Distribution of Reported Dengue Cases (Descriptive Only)
tbl_age <- chso_cases %>%
  mutate(
    age_group = cut(
      age_years,
      breaks = c(-Inf, 9.999, 19.999, 29.999, 39.999, 49.999, 59.999, Inf),
      labels = c("0–9", "10–19", "20–29", "30–39", "40–49", "50–59", "60+")
    )
  ) %>%
  count(age_group, name = "cases") %>%
  mutate(percent = round(100 * cases / sum(cases), 2))
print(tbl_age)
write_csv(tbl_age, "outputs/tables/table3_age_distribution.csv")

# Plot 1: City-Wide Monthly Dengue Cases & Rainfall (2017–2025)
city_ts <- panel_monthly %>%
  group_by(date) %>%
  summarise(cases = sum(cases), rainfall = first(rainfall_mm), .groups = "drop")

scale_factor <- max(city_ts$cases) / max(city_ts$rainfall)

p1 <- ggplot(city_ts, aes(x = date)) +
  geom_col(aes(y = rainfall * scale_factor), fill = "#9ecae1", alpha = 0.7) +
  geom_line(aes(y = cases), color = "#cb181d", linewidth = 0.9) +
  scale_y_continuous(
    name = "Monthly Dengue Cases",
    sec.axis = sec_axis(~ . / scale_factor, name = "Monthly Rainfall (mm)")
  ) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(
    title = "Monthly Dengue Cases and Rainfall in Baguio City (2017–2025)",
    x = "Year"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.title.y.left  = element_text(color = "#cb181d", face = "bold"),
    axis.title.y.right = element_text(color = "#2171b5", face = "bold")
  )
ggsave("outputs/plots/fig1_monthly_cases_rainfall.png", p1, width = 9, height = 4.5, dpi = 300)

# Plot 2: Age Distribution of Reported Dengue Cases
p2 <- ggplot(tbl_age, aes(x = age_group, y = percent)) +
  geom_col(fill = "#2b8cbe", width = 0.7) +
  geom_text(aes(label = paste0(percent, "%")), vjust = -0.4, size = 3.5) +
  ylim(0, max(tbl_age$percent) * 1.15) +
  labs(
    title = "Age Distribution of Reported Dengue Cases in Baguio City (2017–2025)",
    x = "Age Group (Years)",
    y = "Percentage of Reported Cases (%)"
  ) +
  theme_minimal(base_size = 12)
ggsave("outputs/plots/fig2_age_distribution.png", p2, width = 7.5, height = 4.5, dpi = 300)

cat("\nPlots saved in outputs/plots/ and tables saved in outputs/tables/!\n")