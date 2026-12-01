# ==============================================================================
# 01A_fetch_external_data.R — Fetch Weather (NASA POWER), Map (PSGC), & PSA Pop
# ==============================================================================
library(tidyverse)
library(nasapower)
library(sf)
library(rvest)

dir.create("outputs", showWarnings = FALSE)

# 1. NASA POWER Daily -> Monthly Weather (Oct 2016 - Dec 2025)
baguio_daily <- get_power(
  community    = "ag",
  lonlat       = c(120.5960, 16.4023),
  pars         = c("T2M", "RH2M", "PRECTOTCORR"),
  dates        = c("2016-10-01", "2025-12-31"),
  temporal_api = "daily"
)

weather_monthly <- baguio_daily %>%
  group_by(year = YEAR, month = MM) %>%
  summarise(
    temp_c      = mean(T2M, na.rm = TRUE),
    humidity    = mean(RH2M, na.rm = TRUE),
    rainfall_mm = sum(PRECTOTCORR, na.rm = TRUE),
    .groups     = "drop"
  )
saveRDS(weather_monthly, "outputs/weather_monthly_2016_2025.rds")

# 2. Baguio City 129-Barangay Boundaries (PSGC 1430300000, UTM Zone 51N)
map_url <- "https://raw.githubusercontent.com/faeldon/philippines-json-maps/master/latest/geojson/municities/medres/bgysubmuns-municity-1430300000.0.01.json"
baguio_map <- st_read(map_url, quiet = TRUE) %>%
  st_make_valid() %>%
  st_transform(32651) %>%
  mutate(area_km2 = as.numeric(st_area(geometry)) / 1e6)
saveRDS(baguio_map, "outputs/baguio_129_map.rds")

# 3. PSA 2015 & 2020 Barangay Populations (via PhilAtlas)
url_pop <- "https://www.philatlas.com/luzon/car/baguio.html"
tables  <- read_html(url_pop) %>% html_table(fill = TRUE)
pop_df  <- tables[[which(map_int(tables, nrow) >= 129)[1]]] %>%
  rename_with(~ str_squish(str_replace_all(.x, "\\s+", " ")))

col_brgy <- names(pop_df)[1]
col_2020 <- names(pop_df)[str_detect(names(pop_df), "2020") & !str_detect(str_to_lower(names(pop_df)), "percent|change|growth")][1]
col_2015 <- names(pop_df)[str_detect(names(pop_df), "2015") & !str_detect(str_to_lower(names(pop_df)), "percent|change|growth")][1]

psa_pop <- pop_df %>%
  filter(!str_detect(str_to_upper(as.character(.data[[col_brgy]])), "TOTAL")) %>%
  transmute(
    brgy_psa = str_trim(as.character(.data[[col_brgy]])),
    pop_2020 = parse_number(as.character(.data[[col_2020]])),
    pop_2015 = parse_number(as.character(.data[[col_2015]]))
  ) %>%
  filter(!is.na(pop_2020), !is.na(pop_2015))
saveRDS(psa_pop, "outputs/psa_pop_2015_2020.rds")