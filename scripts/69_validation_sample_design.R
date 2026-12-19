# 69_validation_sample_design.R
# Purpose: Build a stratified, blinded manual-validation sample and labelling guide for the aquaculture keyword filter.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(countrycode)
  library(purrr)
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

SCRIPT10_EXTRA_TERMS <- c("gills", "fry", "fingerling", "Oreochromis", "Clarias", "Tilapia")
STRICT_TERMS <- unique(c(AQUACULTURE_KEYWORDS, SCRIPT10_EXTRA_TERMS))

alloc <- tribble(
  ~tax_group,               ~stratum, ~n_target,
  "Vibrio",                 "A",      100L,
  "Vibrio",                 "B",      100L,
  "Vibrio",                 "C",      120L,
  "Vibrio",                 "D",       30L,
  "Aeromonas_Edwardsiella", "A",       80L,
  "Aeromonas_Edwardsiella", "B",       80L,
  "Aeromonas_Edwardsiella", "C",       80L,
  "Aeromonas_Edwardsiella", "D",       20L,
  "Streptococcus",          "A",       40L,
  "Streptococcus",          "B",       20L,
  "Streptococcus",          "C",       60L,
  "Streptococcus",          "D",       10L
)

BLANK_TOKENS <- c("na", "n/a", "missing", "not collected", "not provided",
                  "not applicable", "unknown", "restricted access", "none")

is_blank <- function(x) {
  x <- str_to_lower(str_trim(as.character(x)))
  is.na(x) | x == "" | x %in% BLANK_TOKENS
}

pick <- function(nms, pattern) {
  hit <- nms[str_detect(nms, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) NA_character_ else hit[1]
}

ref_dir <- file.path(PROJECT_ROOT, "Data", "reference")
dir.create(ref_dir, showWarnings = FALSE, recursive = TRUE)
f_vocab <- file.path(ref_dir, "validation_candidate_vocabulary.csv")

if (!file.exists(f_vocab)) {
  vocab0 <- tibble(term = c(
    "salmon", "trout", "bass", "bream", "seabream", "eel", "grouper", "sturgeon",
    "turbot", "flounder", "tuna", "mullet", "snapper", "barramundi", "pangasianodon",
    "ictalurus", "aquatic", "seafood", "pond", "farm", "cage", "tank", "recirculating",
    "hepatopancreas", "kidney", "spleen", "gill", "oyster", "clam", "mussel", "scallop",
    "crab", "lobster", "crayfish", "cucumber", "abalone", "squid", "seawater", "marine",
    "larva", "broodstock"
  ))
  write_csv(vocab0, f_vocab)
}
vocab <- read_csv(f_vocab, show_col_types = FALSE)$term

frame <- bind_rows(lapply(TARGET_GENERA, function(g) {
  f <- file.path(PATH_DATA_PROCESSED, paste0("ncbi_pathogendetection_", g, "_clean.csv"))
  if (!file.exists(f)) stop("Missing clean genus file: ", f)
  d <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(d)
  tibble(
    genus_file       = rep(g, nrow(d)),
    organism_group   = d[[pick(nm, "organism")]],
    biosample        = d[[pick(nm, "^biosample$")]],
    location         = d[[pick(nm, "^location$")]],
    create_date      = d[[pick(nm, "^create date$")]],
    isolation_source = d[[pick(nm, "^isolation source$")]],
    isolation_type   = d[[pick(nm, "^isolation type$")]],
    food_origin      = d[[pick(nm, "^food origin$")]],
    strain           = d[[pick(nm, "^strain$")]],
    isolate          = d[[pick(nm, "^isolate$")]]
  )
})) |>
  mutate(
    country_text = str_trim(str_split_fixed(location, ":", 2)[, 1]),
    iso3 = countrycode(country_text, origin = "country.name", destination = "iso3c", warn = FALSE),
    year = as.integer(str_extract(create_date, "^\\d{4}"))
  ) |>
  filter(!is.na(iso3), !is.na(year), year >= STUDY_START_YEAR, year <= STUDY_END_YEAR)

src_lc <- str_to_lower(frame$isolation_source)
strict_pat <- paste(str_to_lower(STRICT_TERMS), collapse = "|")
vocab_pat  <- paste(str_to_lower(vocab), collapse = "|")

frame <- frame |>
  mutate(
    strict_hit    = !is.na(src_lc) & str_detect(src_lc, strict_pat),
    informative   = !is_blank(isolation_source),
    candidate_hit = !is.na(src_lc) & str_detect(src_lc, vocab_pat),
    tax_group     = if_else(
      genus_file %in% c("Aeromonas", "Edwardsiella"),
      "Aeromonas_Edwardsiella",
      genus_file
    ),
    stratum = case_when(
      strict_hit                  ~ "A",
      informative & candidate_hit ~ "B",
      informative                 ~ "C",
      TRUE                        ~ "D"
    )
  )

iso_path <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
if (!file.exists(iso_path)) stop("Missing analytic isolate file: ", iso_path)
iso <- read_csv(iso_path, col_select = BioSample, col_types = cols(.default = "c"),
                show_col_types = FALSE)

if (sum(frame$strict_hit) != nrow(iso) ||
    !all(iso$BioSample %in% frame$biosample[frame$strict_hit])) {
  stop("Strict filter mismatch: expected ", nrow(iso), " isolates, matched ",
       sum(frame$strict_hit), ".")
}

pop <- frame |> count(tax_group, stratum, name = "N_h")
plan <- alloc |>
  left_join(pop, by = c("tax_group", "stratum")) |>
  mutate(
    N_h = coalesce(N_h, 0L),
    n_h = pmin(n_target, N_h),
    weight = if_else(n_h > 0, N_h / n_h, NA_real_)
  )

set.seed(20260707)
sampled <- frame |>
  inner_join(plan |> select(tax_group, stratum, n_h, N_h, weight),
             by = c("tax_group", "stratum")) |>
  group_split(tax_group, stratum) |>
  map_dfr(function(g) g[sample.int(nrow(g), g$n_h[1]), ]) |>
  slice_sample(prop = 1) |>
  mutate(record_id = sprintf("V%04d", row_number()))

key <- sampled |>
  select(
    record_id, biosample, genus_file, organism_group, iso3, year, tax_group,
    stratum, strict_hit, candidate_hit, informative, N_h, n_h, weight
  )

sheet <- sampled |>
  transmute(
    record_id, organism_group, country = country_text,
    isolation_source, isolation_type, food_origin, strain, isolate,
    class_code = "", note = ""
  )

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)
write_csv(key,   file.path(PATH_OUTPUTS, "Validation_sample_master_key.csv"))
write_csv(sheet, file.path(PATH_OUTPUTS, "Validation_review_sheet.csv"))

guide <- c(
  "LABELLING GUIDE for Validation_review_sheet.csv",
  "Fill ONLY the column class_code. Work alone. Use only the text on the sheet.",
  "Do not search the internet for the isolates. Use one code per row.",
  "",
  "F  Farmed aquatic animal or aquaculture production environment. Needs EXPLICIT farm context in the text:",
  "   farm, pond, hatchery, tank, cage, recirculating system, aquaculture, cultured or farmed animal.",
  "A  Aquatic animal or aquatic animal product with NO stated farm and NO stated retail or food-chain context",
  "   (for example fish, shrimp, tilapia, salmon, kidney of fish, hepatopancreas, gills).",
  "R  Retail, market, restaurant or food-chain seafood (for example retail oyster, imported shrimp, raw seafood sample).",
  "W  Wild or natural aquatic source: sea water, estuary, wild-caught animal, marine mammal, sediment of natural water.",
  "H  Human or human clinical source (stool, blood, patient, hospital, sputum, CSF).",
  "O  Any other identifiable source (non-aquatic animal, soil, air, other environment).",
  "U  Cannot be determined: blank, 'not collected', or text without usable information.",
  "",
  "Rules for difficult cases",
  " 1. If farm AND retail are both stated, choose F only if the sample is from the farm. Otherwise choose R.",
  " 2. A species name alone (for example tilapia, salmon) is A, not F.",
  " 3. Water: pond or farm water is F. Sea water or river water without farm context is W.",
  " 4. Use the note column for anything you are unsure about. Do not change any other column.",
  "",
  "Primary analysis targets (computed later from your codes):",
  "  Explicit aquaculture:        F",
  "  Aquatic animal related:      F + A",
  "  Any seafood or aquatic:      F + A + R"
)
writeLines(guide, file.path(PATH_OUTPUTS, "Validation_labelling_guide.txt"))