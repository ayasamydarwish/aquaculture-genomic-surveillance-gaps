# 00_config.R

if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
library(here)

PROJECT_ROOT <- dirname(here::here())

PATH_DATA_RAW       <- file.path(PROJECT_ROOT, "Data", "raw")
PATH_DATA_PROCESSED <- file.path(PROJECT_ROOT, "Data", "processed")
PATH_OUTPUTS         <- file.path(PROJECT_ROOT, "Outputs")

dir.create(PATH_DATA_RAW,       showWarnings = FALSE, recursive = TRUE)
dir.create(PATH_DATA_PROCESSED, showWarnings = FALSE, recursive = TRUE)
dir.create(PATH_OUTPUTS,        showWarnings = FALSE, recursive = TRUE)

# Study period
STUDY_START_YEAR <- 2010
STUDY_END_YEAR   <- 2025

# Target genera (aquaculture-associated zoonotic bacteria): Add/remove genera here; every script that queries by organism reads this list.Plesiomonas was removed 2026-07-13: confirmed zero genuine matches in NCBI Pathogen Detection (all 538 raw hits were contamination from unrelated organisms) — NCBI does not appear to curate a Plesiomonas organism group.
TARGET_GENERA <- c("Aeromonas", "Vibrio", "Edwardsiella", "Streptococcus")

# Isolation-source keyword list. Used to filter BioSample/Pathogen Detection records to aquaculture-relevant isolates.
AQUACULTURE_KEYWORDS <- c(
  "aquaculture", "fish farm", "fish pond", "hatchery", "tilapia",
  "catfish", "carp", "Oreochromis", "pangasius", "shrimp", "prawn",
  "fish", "pond water", "farmed fish"
)

# Country scope: ISO3 codes. Egypt is the sentinel/spotlight country; comparators are the other top global aquaculture producers per FAO SOFIA (2024), used to give the model enough spatial variation to be identifiable.
COUNTRIES_ISO3 <- c(
  "EGY", "CHN", "IDN", "IND", "VNM", "BGD", "PHL", "KOR", "NOR", "CHL",
  "THA", "BRA", "NGA", "MEX"
)

# Bounding boxes for remote-sensing extraction (lon/lat). coordinates inside the extraction script itself.
BOUNDING_BOXES <- data.frame(
  region     = c("Nile_Delta_Egypt"),
  lon_min    = c(30.0),
  lon_max    = c(32.5),
  lat_min    = c(30.5),
  lat_max    = c(31.7),
  stringsAsFactors = FALSE
)

# World Bank Governance Indicator codes (WGI)
WGI_INDICATORS <- c(
  "RQ.EST",  # Regulatory Quality
  "GE.EST",  # Government Effectiveness
  "CC.EST",  # Control of Corruption
  "RL.EST"   # Rule of Law
)

# NCBI settings
NCBI_API_KEY   <- Sys.getenv("NCBI_API_KEY", unset = "")
NCBI_EMAIL     <- Sys.getenv("NCBI_EMAIL", unset = "")   # set in .Renviron too
NCBI_RETMAX    <- 5000     # max BioSample records to pull per query batch

# UN Comtrade settings. Free subscription key from https://comtradedeveloper.un.org/profile.
COMTRADE_API_KEY <- Sys.getenv("COMTRADE_API_KEY", unset = "")
# The real, valid 6-digit HS codes for antibiotic-containing medicaments are 300410 (containing penicillins/streptomycins) and 300420 (containing other antibiotics).
# IMPORTANT LIMITATION: the international 6-digit HS system does not split "veterinary" from "human" antibiotics — that split only exists at some countries' 8-10 digit national tariff-line level, which UN Comtrade's public API does not expose uniformly across countries. So this is a proxy for total antibiotic-medicament trade (human + veterinary mixed), not veterinary-only.
COMTRADE_HS_CODES <- c("300410", "300420")

# Reproducibility
set.seed(20260707)