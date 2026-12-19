# 14_clean_fishstat_production.R
# Purpose: Collapse FishStat aquaculture production data to a country-year total panel.

library(dplyr)
library(readr)
library(here)
library(stringr)

candidate_paths <- c(
  file.path(dirname(here::here()), "Data", "00_config.R"),
  here::here("Data", "00_config.R"),
  here::here("00_config.R"),
  "00_config.R"
)
config_path <- candidate_paths[file.exists(candidate_paths)][1]
if (is.na(config_path)) stop("Cannot locate 00_config.R.")
source(config_path)

raw_path <- file.path(PATH_DATA_PROCESSED, "fishstat_aquaculture_filtered.csv")
if (!file.exists(raw_path)) stop("Cannot find ", raw_path, ".")

fish_raw <- read_csv(raw_path, show_col_types = FALSE)

year_col <- names(fish_raw)[str_detect(str_to_lower(names(fish_raw)), "^year$")][1]
iso3_col <- names(fish_raw)[str_detect(str_to_lower(names(fish_raw)), "^iso3$|iso3c")][1]
value_col <- names(fish_raw)[str_detect(str_to_lower(names(fish_raw)),
                                        "value|quantity|production|catch|tonnes|tons")][1]

if (any(is.na(c(year_col, iso3_col, value_col)))) {
  stop("Could not detect year, ISO3, or value columns.")
}

production_panel <- fish_raw %>%
  group_by(iso3 = .data[[iso3_col]], year = as.integer(.data[[year_col]])) %>%
  summarise(total_aquaculture_production = sum(suppressWarnings(as.numeric(.data[[value_col]])), na.rm = TRUE),
            .groups = "drop") %>%
  filter(!is.na(iso3), !is.na(year))

out_path <- file.path(PATH_DATA_PROCESSED, "fishstat_country_year_panel.csv")
write_csv(production_panel, out_path)