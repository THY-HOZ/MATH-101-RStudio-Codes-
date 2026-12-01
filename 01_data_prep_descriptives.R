# ==============================================================================
# 01_data_prep_descriptives.R — Part A: CHSO Dengue Data Cleaning (2017–2025)
# ==============================================================================
library(tidyverse)
library(readxl)

file_chso <- "Copy of Copy of Dengue 2017-2026.xlsx"
dir.create("outputs", showWarnings = FALSE)

# Helper to standardize barangay names across tabs (fixes spacing & Ñ encoding)
std_brgy <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    str_to_upper() %>%
    str_replace_all("Ã‘", "Ñ") %>%
    str_replace_all("A\\.BONIFACIO", "A. BONIFACIO") %>%
    str_replace_all("SUBDIVISION\\(QUEZON", "SUBDIVISION (QUEZON") %>%
    str_squish()
}

# 1. Official 129-barangay master list from Yearly Count tab
master_brgy <- read_excel(file_chso, sheet = "Yearly Count") %>%
  filter(str_starts(as.character(CODE), "PH")) %>%
  transmute(
    brgy_code = str_trim(as.character(CODE)),
    barangay  = std_brgy(BRGY)
  ) %>%
  distinct()

stopifnot(nrow(master_brgy) == 129)

# 2. Clean 2017–2024 sheet
d1 <- read_excel(file_chso, sheet = "DENGUE 2017-2024", guess_max = 30000) %>%
  filter(
    !is.na(Year),
    Year >= 2017, Year <= 2024,
    !is.na(MorbidityMonth),
    str_detect(str_to_upper(as.character(Muncity)), "BAGUIO")
  ) %>%
  transmute(
    year        = as.integer(Year),
    month       = as.integer(MorbidityMonth),
    barangay    = std_brgy(`Barangay (Fixed)`),
    full_name   = str_squish(str_to_upper(as.character(FullName))),
    age_years   = as.numeric(AgeYears),
    sex         = str_to_upper(str_sub(str_trim(as.character(Sex)), 1, 1)),
    case_class  = recode(str_to_upper(str_trim(as.character(CaseClassification))),
                         "C" = "Confirmed", "P" = "Probable", "S" = "Suspect")
  ) %>%
  filter(barangay != "OUTSIDE BAGUIO")

# 3. Clean 2025 sheet (rescues 16 Balsigan cases marked OUTSIDE BAGUIO)
d2 <- read_excel(file_chso, sheet = "DENGUE 2025-present", guess_max = 10000) %>%
  filter(
    !is.na(Year),
    Year == 2025,
    !is.na(`MORBIDITY MONTH`),
    str_detect(str_to_upper(as.character(`(Current Address) City / Municipality`)), "BAGUIO")
  ) %>%
  mutate(
    brgy_fixed_clean = std_brgy(`Barangay (Fixed)`),
    brgy_raw_clean   = std_brgy(`(Current Address) Barangay`),
    barangay = if_else(
      brgy_fixed_clean == "OUTSIDE BAGUIO" & brgy_raw_clean == "BALSIGAN",
      "BALSIGAN",
      brgy_fixed_clean
    )
  ) %>%
  transmute(
    year        = as.integer(Year),
    month       = as.integer(`MORBIDITY MONTH`),
    barangay    = barangay,
    full_name   = str_squish(str_to_upper(as.character(FULLNAME))),
    age_years   = as.numeric(`Age in Years`),
    sex         = str_to_upper(str_sub(str_trim(as.character(Sex)), 1, 1)),
    case_class  = str_to_title(str_trim(as.character(`case classification`)))
  ) %>%
  filter(barangay != "OUTSIDE BAGUIO")

# 4. Combine, verify 100% match to 129 barangays, and deduplicate
chso_cases <- bind_rows(d1, d2) %>%
  filter(barangay %in% master_brgy$barangay) %>%
  distinct(full_name, age_years, year, month, .keep_all = TRUE) %>%
  dplyr::select(-full_name)

cat("Total clean Baguio cases (2017-2025):", nrow(chso_cases), "\n")
print(count(chso_cases, year))

# 5. Build complete 129 barangays x 108 months = 13,932 rows (zero-filled)
chso_monthly <- expand_grid(
  master_brgy,
  year  = 2017:2025,
  month = 1:12
) %>%
  left_join(
    chso_cases %>% count(barangay, year, month, name = "cases"),
    by = c("barangay", "year", "month")
  ) %>%
  mutate(cases = replace_na(cases, 0L)) %>%
  arrange(barangay, year, month)

stopifnot(nrow(chso_monthly) == 13932)
cat("Zero-case barangay-months:",
    sum(chso_monthly$cases == 0),
    sprintf("(%.1f%%)\n", 100 * mean(chso_monthly$cases == 0)))

# Save intermediate outputs
saveRDS(chso_cases,   "outputs/chso_cases_clean.rds")
saveRDS(chso_monthly, "outputs/chso_monthly_counts.rds")
saveRDS(master_brgy,  "outputs/master_129_brgys.rds")