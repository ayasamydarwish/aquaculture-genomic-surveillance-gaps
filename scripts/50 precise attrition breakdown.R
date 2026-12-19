# 50_precise_attrition_breakdown.R
# Purpose: Compute exact mutually exclusive attrition categories and unmatched location strings for isolates.

library(dplyr)
library(readr)
library(here)
library(stringr)
library(countrycode)
library(purrr)

candidate_paths <- c(
  file.path(dirname(here::here()), "Data", "00_config.R"),
  here::here("Data", "00_config.R"),
  here::here("00_config.R"),
  "00_config.R"
)
config_path <- candidate_paths[file.exists(candidate_paths)][1]
if (is.na(config_path)) stop("Cannot locate 00_config.R.")
source(config_path)

load_one_genus <- function(genus) {
  path <- file.path(PATH_DATA_PROCESSED, paste0("ncbi_pathogendetection_", genus, "_clean.csv"))
  if (!file.exists(path)) return(NULL)
  df <- read_csv(path, show_col_types = FALSE)
  df$source_genus_query <- genus
  df
}
all_isolates <- map_df(TARGET_GENERA, load_one_genus)
n_total <- nrow(all_isolates)

loc_col <- names(all_isolates)[str_detect(str_to_lower(names(all_isolates)), "^location$")][1]
date_col <- names(all_isolates)[str_detect(str_to_lower(names(all_isolates)), "create date")][1]

all_isolates <- all_isolates %>%
  mutate(
    location_raw = .data[[loc_col]],
    date_raw = .data[[date_col]],
    location_is_na_or_blank = is.na(location_raw) | str_trim(location_raw) == "",
    date_is_na_or_blank = is.na(date_raw) | str_trim(date_raw) == "",
    country_raw = str_trim(str_split_fixed(location_raw, ":", 2)[, 1]),
    iso3 = countrycode(country_raw, origin = "country.name", destination = "iso3c", warn = FALSE),
    year = as.integer(str_extract(date_raw, "^\\d{4}")),
    location_resolves = !is.na(iso3),
    date_resolves = !is.na(year)
  )

breakdown <- all_isolates %>%
  mutate(category = case_when(
    location_resolves & date_resolves ~ "A. Both resolve (kept)",
    location_is_na_or_blank & date_is_na_or_blank ~ "B. Both fields entirely missing",
    location_is_na_or_blank & date_resolves ~ "C. Location missing, date fine",
    !location_is_na_or_blank & !location_resolves & date_is_na_or_blank ~ "D. Location text present but unmatched, AND date missing",
    !location_is_na_or_blank & !location_resolves & date_resolves ~ "E. Location text present but unmatched, date fine",
    location_resolves & date_is_na_or_blank ~ "F. Location fine, date missing",
    location_resolves & !location_is_na_or_blank & !date_resolves & !date_is_na_or_blank ~ "G. Location fine, date text present but unparseable",
    TRUE ~ "H. Other/unclassified"
  )) %>%
  count(category, sort = TRUE) %>%
  mutate(pct_of_total = round(100 * n / n_total, 2))

category_e_strings <- all_isolates %>%
  filter(!location_is_na_or_blank, !location_resolves, date_resolves) %>%
  count(country_raw, sort = TRUE)

write_csv(breakdown, file.path(PATH_DATA_PROCESSED, "attrition_exact_breakdown.csv"))
write_csv(category_e_strings, file.path(PATH_DATA_PROCESSED, "attrition_unmatched_location_strings.csv"))