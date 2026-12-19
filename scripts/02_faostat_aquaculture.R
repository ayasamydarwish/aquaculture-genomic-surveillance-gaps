# =============================================================================
# 02_faostat_aquaculture.R
# Purpose: get FAO aquaculture production statistics for the countries/years in 00_config.R.
# aquaculture/fishery statistics are NOT part of FAOSTAT proper (crops/livestock domains only) — they live on FAO's separate FishStat system.

required_pkgs <- c("fishstat", "dplyr", "readr", "here", "countrycode")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(fishstat)
library(dplyr)
library(readr)
library(here)
library(countrycode)

# Load Configuration.
config_path <- here::here("00_config.R")
if (!file.exists(config_path)) {
  config_path <- "00_config.R" 
}
if (!file.exists(config_path)) {
  stop("Cannot locate 00_config.R. Ensure it is in the same directory as this script.")
}
source(config_path)

# Load the shipped data objects
data(aquaculture, package = "fishstat")
data(country, package = "fishstat")
data(area, package = "fishstat")
data(species, package = "fishstat")
data(measure, package = "fishstat")

# Build a country crosswalk to ISO3
name_col_candidates <- c("country_name", "name", "country")
name_col <- intersect(name_col_candidates, names(country))[1]

if (is.na(name_col)) {
  stop("Could not find a country-name column in fishstat's `country` lookup table. ",
       "Run names(country) and view(country) to inspect it, then tell me the ",
       "right column name and I will fix this line.")
}

country_xwalk <- country %>%
  mutate(iso3 = countrycode(.data[[name_col]], origin = "country.name", destination = "iso3c")) %>%
  filter(iso3 %in% COUNTRIES_ISO3)

message("Matched ", nrow(country_xwalk), " of ", length(COUNTRIES_ISO3),
        " configured countries in the fishstat country table.")

# Join aquaculture production to the country crosswalk and filter aquaculture` has a `country` key column linking to the `country` lookup table (per package documentation); `year` is the time column.
join_col <- intersect(names(aquaculture), names(country))[1]

aquaculture_filtered <- aquaculture %>%
  inner_join(country_xwalk, by = join_col) %>%
  filter(year >= STUDY_START_YEAR, year <= STUDY_END_YEAR)

out_path <- file.path(PATH_DATA_PROCESSED, "fishstat_aquaculture_filtered.csv")
write_csv(aquaculture_filtered, out_path)
message("Saved: ", out_path, " (", nrow(aquaculture_filtered), " rows)")

# Sanity check
egypt_rows <- aquaculture_filtered %>% filter(iso3 == "EGY")
message("Egypt rows in filtered aquaculture data: ", nrow(egypt_rows))
if (nrow(egypt_rows) == 0) {
  message("WARNING")
}