# 01_ncbi_biosample_extraction.R
# Purpose: pull BioSample metadata for aquaculture-associated isolates of the target genera (defined in 00_config.R) from NCBI, using the public E-utilities API. This gives real collection dates, country/location text, isolation source, and host which is the raw material for the country-year panel.
required_pkgs <- c("rentrez", "xml2", "dplyr", "purrr", "readr", "here", "stringr")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(rentrez)
library(xml2)
library(dplyr)
library(purrr)
library(readr)
library(here)
library(stringr)

# Load Configuration
config_path <- here::here("00_config.R")
if (!file.exists(config_path)) {
  # Fallback just in case the working directory is already mapped directly
  config_path <- "00_config.R" 
}
if (!file.exists(config_path)) {
  stop("Cannot locate 00_config.R. Ensure it is in the same directory as this script.")
}
source(config_path)

if (nchar(NCBI_API_KEY) > 0) set_entrez_key(NCBI_API_KEY)
if (nchar(NCBI_EMAIL) == 0) {
  message("NOTE: no NCBI_EMAIL set in .Renviron. NCBI requests you supply one ",
          "for high-volume programmatic use, though it is not strictly required.")
}

# Build the search query dynamically from config
organism_clause <- paste0("(", paste0(TARGET_GENERA, "[Organism]", collapse = " OR "), ")")
keyword_clause  <- paste0("(", paste0('"', AQUACULTURE_KEYWORDS, '"[All Fields]', collapse = " OR "), ")")
query <- paste(organism_clause, "AND", keyword_clause)

message("BioSample query:\n", query)

# Search with history
search_res <- entrez_search(
  db = "biosample",
  term = query,
  retmax = 0,
  use_history = TRUE
)

total_hits <- search_res$count
message("Total BioSample records matching query: ", total_hits)

if (total_hits == 0) {
  stop("No records found. Check AQUACULTURE_KEYWORDS / TARGET_GENERA in 00_config.R, ",
       "or test a shorter query directly on https://www.ncbi.nlm.nih.gov/biosample/ first.")
}

n_to_fetch <- min(total_hits, NCBI_RETMAX)
batch_size <- 200
starts <- seq(0, n_to_fetch - 1, by = batch_size)

# Helper: parse one BioSample XML record into a single row data frame
parse_biosample_xml <- function(xml_chunk) {
  doc <- read_xml(xml_chunk)
  samples <- xml_find_all(doc, ".//BioSample")
  
  map_df(samples, function(s) {
    acc        <- xml_attr(s, "accession")
    organism   <- xml_text(xml_find_first(s, ".//Organism/OrganismName"))
    
    get_attr <- function(attr_name) {
      node <- xml_find_first(s, paste0('.//Attribute[@attribute_name="', attr_name, '"]'))
      if (is.na(node)) NA_character_ else xml_text(node)
    }
    
    tibble(
      biosample_accession = acc,
      organism            = organism,
      collection_date      = get_attr("collection_date"),
      geo_loc_name          = get_attr("geo_loc_name"),
      isolation_source      = get_attr("isolation_source"),
      host                   = get_attr("host"),
      strain                 = get_attr("strain"),
      lat_lon                = get_attr("lat_lon")
    )
  })
}

# Fetch in batches
all_records <- list()

for (i in seq_along(starts)) {
  message("Fetching batch ", i, " of ", length(starts), " (start = ", starts[i], ")")
  
  xml_chunk <- entrez_fetch(
    db = "biosample",
    web_history = search_res$web_history,
    rettype = "full",
    retmode = "xml",
    retstart = starts[i],
    retmax = batch_size
  )
  
  parsed <- tryCatch(parse_biosample_xml(xml_chunk), error = function(e) {
    message("  Parse error on batch ", i, ": ", conditionMessage(e))
    NULL
  })
  
  if (!is.null(parsed)) all_records[[i]] <- parsed
  
  # Respect NCBI rate limits: 10/sec with an API key, 3/sec without.
  Sys.sleep(if (nchar(NCBI_API_KEY) > 0) 0.12 else 0.4)
}

biosample_df <- bind_rows(all_records) %>% distinct()

message("Parsed ", nrow(biosample_df), " BioSample records.")

# Save raw
out_path <- file.path(PATH_DATA_RAW, "ncbi_biosample_raw.csv")
write_csv(biosample_df, out_path)
message("Saved: ", out_path)

# Quick, non-destructive completeness check (for the sensitivity/ missingness analysis later — does not filter or drop anything)
completeness <- biosample_df %>%
  summarise(across(everything(), ~ mean(!is.na(.) & . != ""))) %>%
  tidyr::pivot_longer(everything(), names_to = "field", values_to = "prop_non_missing")

write_csv(completeness, file.path(PATH_DATA_PROCESSED, "ncbi_biosample_field_completeness.csv"))
print(completeness)