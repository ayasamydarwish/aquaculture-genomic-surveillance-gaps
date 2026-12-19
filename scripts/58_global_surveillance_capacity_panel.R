# 58_global_surveillance_capacity_panel.R
# Purpose: Build a country-year genomic surveillance capacity panel across all target genera and quantify aquaculture sector neglect.

library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(countrycode)

path_processed <- "../Data/processed"
path_out       <- "../Outputs"

genus_files <- c(
  Aeromonas     = file.path(path_processed, "ncbi_pathogendetection_Aeromonas_clean.csv"),
  Vibrio        = file.path(path_processed, "ncbi_pathogendetection_Vibrio_clean.csv"),
  Edwardsiella  = file.path(path_processed, "ncbi_pathogendetection_Edwardsiella_clean.csv"),
  Streptococcus = file.path(path_processed, "ncbi_pathogendetection_Streptococcus_clean.csv")
)

study_years <- 2010:2025

raw_all <- map_dfr(genus_files, function(f) {
  read_csv(f, show_col_types = FALSE) %>% select(Location, `Create date`, BioSample)
}, .id = "genus") %>%
  mutate(
    year         = as.integer(str_sub(`Create date`, 1, 4)),
    country_text = str_trim(str_split_fixed(Location, ":", 2)[, 1])
  ) %>%
  filter(!is.na(country_text), country_text != "",
         !is.na(year), year >= min(study_years), year <= max(study_years)) %>%
  mutate(iso3 = countrycode(country_text, origin = "country.name", destination = "iso3c"))

unmatched <- raw_all %>% filter(is.na(iso3)) %>% count(country_text, sort = TRUE)
write_csv(unmatched, file.path(path_out, "unmatched_location_strings_genus.csv"))

capacity_panel <- raw_all %>%
  filter(!is.na(iso3)) %>%
  count(iso3, year, name = "total_isolates_any_source")
write_csv(capacity_panel, file.path(path_out, "Table_global_capacity_country_year.csv"))

cy_panel <- read_csv(file.path(path_processed, "ncbi_country_year_panel.csv"),
                     show_col_types = FALSE) %>%
  select(iso3, year, n_isolates_aquaculture, n_isolates_any_source_all_genera)

validation <- cy_panel %>%
  left_join(capacity_panel, by = c("iso3", "year")) %>%
  mutate(diff = n_isolates_any_source_all_genera - total_isolates_any_source)
write_csv(validation, file.path(path_out, "Table_global_capacity_validation_check.csv"))

full_panel <- capacity_panel %>%
  left_join(cy_panel %>% select(iso3, year, n_isolates_aquaculture),
            by = c("iso3", "year")) %>%
  mutate(
    n_isolates_aquaculture = coalesce(n_isolates_aquaculture, 0L),
    sector_ratio = n_isolates_aquaculture / total_isolates_any_source
  )

country_summary <- full_panel %>%
  group_by(iso3) %>%
  summarise(
    total_isolates             = sum(total_isolates_any_source),
    total_aquaculture_isolates = sum(n_isolates_aquaculture),
    years_active               = n_distinct(year),
    sector_ratio_overall       = total_aquaculture_isolates / total_isolates,
    .groups = "drop"
  ) %>%
  arrange(desc(total_isolates))
write_csv(country_summary, file.path(path_out, "Table_sector_neglect_country_summary.csv"))