# 73_repository_coverage_check.R
# Purpose: Query NCBI BioSample counts for target genera and aquaculture keywords across FAO panel countries to compare against Pathogen Detection.

suppressPackageStartupMessages({
  library(rentrez)
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(purrr)
  library(countrycode)
  library(here)
})

candidate_paths <- c(
  file.path(dirname(here::here()), "Data", "00_config.R"),
  here::here("Data", "00_config.R"),
  here::here("00_config.R"),
  "00_config.R"
)
config_path <- candidate_paths[file.exists(candidate_paths)][1]
if (is.na(config_path)) stop("Cannot locate 00_config.R.")
source(config_path)

if (exists("NCBI_API_KEY") && nchar(NCBI_API_KEY) > 0) set_entrez_key(NCBI_API_KEY)

fld <- entrez_db_searchable("biosample")
print(fld)

fao_path <- file.path(PATH_DATA_PROCESSED, "fishstat_country_year_panel.csv")
pd_path  <- file.path(PATH_OUTPUTS, "Table_sector_gap_country_d2.csv")
if (!file.exists(fao_path)) stop("Missing FAO panel file: ", fao_path)
if (!file.exists(pd_path))  stop("Missing sector-gap country table: ", pd_path)

fao <- read_csv(fao_path, show_col_types = FALSE) |> distinct(iso3)
pd  <- read_csv(pd_path, show_col_types = FALSE) |>
  select(iso3, pd_d2_isolates = n, pd_d2_aquaculture = aq)

org_term <- "(Aeromonas[Organism] OR Vibrio[Organism] OR Edwardsiella[Organism])"
kw <- paste0('"', unique(AQUACULTURE_KEYWORDS), '"[All Fields]', collapse = " OR ")
sleep_sec <- if (exists("NCBI_API_KEY") && nchar(NCBI_API_KEY) > 0) 0.15 else 0.4

count_q <- function(term) {
  Sys.sleep(sleep_sec)
  tryCatch(
    as.integer(entrez_search(db = "biosample", term = term, retmax = 0L)$count),
    error = function(e) NA_integer_
  )
}

country_terms <- function(iso) {
  nm <- unique(na.omit(c(
    countrycode(iso, "iso3c", "country.name", warn = FALSE),
    countrycode(iso, "iso3c", "un.name.en", warn = FALSE)
  )))
  paste0("(", paste0('"', nm, '"[All Fields]', collapse = " OR "), ")")
}

res <- fao |>
  mutate(
    biosample_all  = map_int(iso3, ~ count_q(paste(org_term, "AND", country_terms(.x)))),
    biosample_fish = map_int(iso3, ~ count_q(paste(org_term, "AND", country_terms(.x), "AND (", kw, ")")))
  ) |>
  left_join(pd, by = "iso3") |>
  mutate(country = countrycode(iso3, "iso3c", "country.name", warn = FALSE)) |>
  select(country, iso3, biosample_all, biosample_fish, pd_d2_isolates, pd_d2_aquaculture)

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)
write_csv(res, file.path(PATH_OUTPUTS, "Table_biosample_vs_pathogendetection_counts.csv"))