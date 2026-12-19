# 10_clean_ncbi_isolates_panel.R
# Purpose: turn the 4 cleaned NCBI genus files into a country year panel of resistance-gene prevalence in aquaculture-associated isolates, with an explicit, documented attrition trail (this IS the data behind planned Figure 1, the inclusion flow diagram) and a sequencing-effort denominator (total isolates of that genus from that country-year, regardless of source) so raw prevalence isn't confused with how much a country sequences.

required_pkgs <- c("dplyr", "readr", "here", "stringr", "countrycode", "purrr", "tidyr")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(dplyr)
library(readr)
library(here)
library(stringr)
library(countrycode)
library(purrr)
library(tidyr)

candidate_paths <- c(
  file.path(dirname(here::here()), "Data", "00_config.R"),
  here::here("Data", "00_config.R"),
  here::here("00_config.R"),
  "00_config.R"
)
config_path <- candidate_paths[file.exists(candidate_paths)][1]
if (is.na(config_path)) stop("Cannot locate 00_config.R.")
source(config_path)

# Fish-specific unambiguous terms only — deliberately NOT including generic anatomical words like "kidney" or "skin" alone, since these files have no host column and generic terms would reintroduce the contamination problem
FISH_SPECIFIC_TERMS <- c(AQUACULTURE_KEYWORDS, "gills", "fry", "fingerling",
                         "Oreochromis", "Clarias", "Tilapia")

# 1: load and stack all 4 cleaned genus files
load_one_genus <- function(genus) {
  path <- file.path(PATH_DATA_PROCESSED, paste0("ncbi_pathogendetection_", genus, "_clean.csv"))
  if (!file.exists(path)) {
    message(genus, ": clean file not found at ", path, " — skipping.")
    return(NULL)
  }
  df <- read_csv(path, show_col_types = FALSE)
  df$source_genus_query <- genus
  df
}

all_isolates <- map_df(TARGET_GENERA, load_one_genus)
n_step0_total <- nrow(all_isolates)
message("Step 0 — total isolates across ", length(TARGET_GENERA), " genus files: ", n_step0_total)

# 2: show the raw AMR genotypes field for the first 5 rows, so we can both eyeball the actual format before trusting the parser
amr_col <- names(all_isolates)[str_detect(str_to_lower(names(all_isolates)), "amr genotype")][1]
message("\nAMR genotypes column detected as: '", amr_col, "'")
message("First 5 raw values (inspect these before trusting the parsed output below):")
print(head(all_isolates[[amr_col]], 5))

# 3: parse country from the free text Location field
loc_col <- names(all_isolates)[str_detect(str_to_lower(names(all_isolates)), "^location$")][1]
date_col <- names(all_isolates)[str_detect(str_to_lower(names(all_isolates)), "create date")][1]
isosource_col <- names(all_isolates)[str_detect(str_to_lower(names(all_isolates)), "isolation source")][1]

all_isolates <- all_isolates %>%
  mutate(
    country_raw = str_trim(str_split_fixed(.data[[loc_col]], ":", 2)[, 1]),
    iso3 = countrycode(country_raw, origin = "country.name", destination = "iso3c", warn = FALSE),
    year = as.integer(str_extract(.data[[date_col]], "^\\d{4}"))
  )

n_step1_has_country_year <- all_isolates %>% filter(!is.na(iso3), !is.na(year)) %>% nrow()
message("\nStep 1 — isolates with a resolvable country AND year: ", n_step1_has_country_year,
        " of ", n_step0_total, " (", round(100 * n_step1_has_country_year / n_step0_total, 1), "%)")

# Step 1b: bound to the study window
n_before_window <- all_isolates %>% filter(!is.na(iso3), !is.na(year)) %>% nrow()
all_isolates <- all_isolates %>%
  filter(is.na(year) | (year >= STUDY_START_YEAR & year <= STUDY_END_YEAR))
n_after_window <- all_isolates %>% filter(!is.na(iso3), !is.na(year)) %>% nrow()
message("Step 1b — bounded to study window ", STUDY_START_YEAR, "-", STUDY_END_YEAR, ": ",
        n_after_window, " of ", n_before_window, " kept (",
        n_before_window - n_after_window, " out-of-window isolates dropped)")
n_step1_has_country_year <- n_after_window

unresolved_countries <- all_isolates %>%
  filter(is.na(iso3), !is.na(country_raw), country_raw != "") %>%
  count(country_raw, sort = TRUE) %>%
  head(20)
message("Top unresolved location strings (for manual review if this list looks fixable):")
print(unresolved_countries)

# 4: filter to fish/aquaculture-relevant isolation source
effort_denominator <- all_isolates %>%
  filter(!is.na(iso3), !is.na(year)) %>%
  count(iso3, year, source_genus_query, name = "n_isolates_any_source")

aquaculture_pattern <- paste(FISH_SPECIFIC_TERMS, collapse = "|")
all_isolates_filtered <- all_isolates %>%
  filter(!is.na(iso3), !is.na(year)) %>%
  filter(str_detect(str_to_lower(.data[[isosource_col]]), str_to_lower(aquaculture_pattern)))

n_step2_aquaculture <- nrow(all_isolates_filtered)
message("\nStep 2 — of those, isolation source matches a fish/aquaculture-specific term: ",
        n_step2_aquaculture, " of ", n_step1_has_country_year,
        " (", round(100 * n_step2_aquaculture / n_step1_has_country_year, 1), "%)")
message("This is a deliberately conservative filter (specificity over sensitivity) since ",
        "these files have no host column. Document this attrition chain as Figure 1.")

# Step 5: parse AMR genotype strings into gene tokens and drug classes
parse_amr_genes <- function(raw_string) {
  if (is.na(raw_string) || raw_string == "") return(character(0))
  tokens <- str_split(raw_string, "[,;\\n]+")[[1]] %>% str_trim()
  # Drop method/quality-group labels like "Complete (3)", "HMM (2)", "Partial end of contig (1)", "Point (2)"
  tokens <- tokens[!str_detect(tokens, "^(Complete|Partial.*|HMM|Point)\\s*\\(\\d+\\)$")]
  tokens <- tokens[tokens != ""]
  # Strip "=COMPLETE" / "=PARTIAL" style suffixes if present
  tokens <- str_replace(tokens, "=.*$", "")
  tokens
}

# Intrinsic/chromosomal marker exclusion
AEROMONAS_INTRINSIC_GENES <- c("cphA", "cepH", "cepS", "ampS")

is_intrinsic_gene <- function(gene, genus) {
  if (genus != "Aeromonas") return(FALSE)
  gene_base <- str_extract(gene, "^[^_]+")  # strip allele suffixes like cphA-2
  gene_base %in% AEROMONAS_INTRINSIC_GENES
}

classify_gene <- function(gene) {
  g <- str_to_lower(gene)
  case_when(
    str_detect(g, "^bla")                     ~ "beta_lactam",
    str_detect(g, "^tet")                     ~ "tetracycline",
    str_detect(g, "^sul")                     ~ "sulfonamide",
    str_detect(g, "^(aac|aph|ant|aad)")        ~ "aminoglycoside",
    str_detect(g, "^qnr")                     ~ "quinolone",
    str_detect(g, "^(erm|mph|msr)")            ~ "macrolide",
    str_detect(g, "^(cat|floR|cml)")           ~ "phenicol",
    str_detect(g, "^(dfr)")                    ~ "trimethoprim",
    TRUE                                       ~ "other"
  )
}

all_isolates_filtered <- all_isolates_filtered %>%
  mutate(
    amr_gene_list = map(.data[[amr_col]], parse_amr_genes),
    n_amr_genes = map_int(amr_gene_list, length),
    any_resistance_gene = n_amr_genes > 0,
    amr_classes = map(amr_gene_list, ~ unique(map_chr(.x, classify_gene))),
    # ---- Acquired-only version: strip intrinsic Aeromonas markers before counting ----
    amr_gene_list_acquired = map2(amr_gene_list, source_genus_query, function(genes, genus) {
      if (length(genes) == 0) return(character(0))  # guard: sapply on empty input misbehaves
      genes[!sapply(genes, is_intrinsic_gene, genus = genus)]
    }),
    n_amr_genes_acquired = map_int(amr_gene_list_acquired, length),
    any_resistance_gene_acquired = n_amr_genes_acquired > 0
  )

message("\nStep 3 — of the aquaculture-relevant isolates, proportion with at least one ",
        "parsed resistance gene (ANY, including intrinsic/chromosomal): ",
        round(100 * mean(all_isolates_filtered$any_resistance_gene), 1), "%")
message("Step 3b — same, but EXCLUDING well-documented Aeromonas intrinsic markers ",
        "(cphA/cepH/cepS/ampS) — the more defensible headline number: ",
        round(100 * mean(all_isolates_filtered$any_resistance_gene_acquired), 1), "%")

aeromonas_only <- all_isolates_filtered %>% filter(source_genus_query == "Aeromonas")
message("Aeromonas specifically: ", round(100 * mean(aeromonas_only$any_resistance_gene), 1),
        "% (any) vs ", round(100 * mean(aeromonas_only$any_resistance_gene_acquired), 1),
        "% (acquired-only) — this gap is the intrinsic-gene inflation being corrected for.")

# Expand class flags into their own columns (one binary column per drug class), computed for BOTH the any-gene list and the acquired-only list.
all_classes <- c("beta_lactam", "tetracycline", "sulfonamide", "aminoglycoside",
                 "quinolone", "macrolide", "phenicol", "trimethoprim", "other")
all_isolates_filtered <- all_isolates_filtered %>%
  mutate(amr_classes_acquired = map(amr_gene_list_acquired, ~ unique(map_chr(.x, classify_gene))))

for (cl in all_classes) {
  all_isolates_filtered[[paste0("has_", cl)]] <- map_lgl(all_isolates_filtered$amr_classes, ~ cl %in% .x)
  all_isolates_filtered[[paste0("has_", cl, "_acquired")]] <- map_lgl(all_isolates_filtered$amr_classes_acquired, ~ cl %in% .x)
}

# Step 6: save the isolate-level analytic file
isolate_level_out <- all_isolates_filtered %>%
  select(source_genus_query, iso3, year, country_raw, all_of(isosource_col),
         BioSample, any_resistance_gene, n_amr_genes,
         any_resistance_gene_acquired, n_amr_genes_acquired,
         starts_with("has_"), all_of(amr_col))

write_csv(isolate_level_out, file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv"))

# 7: aggregate to the country-year panel (the actual unit of analysis)
country_year_panel <- all_isolates_filtered %>%
  group_by(iso3, year) %>%
  summarise(
    n_isolates_aquaculture = n(),
    n_with_resistance_gene = sum(any_resistance_gene),
    prop_resistance_gene = mean(any_resistance_gene),
    n_with_resistance_gene_acquired = sum(any_resistance_gene_acquired),
    prop_resistance_gene_acquired = mean(any_resistance_gene_acquired),
    across(starts_with("has_"), ~ mean(.x), .names = "prop_{.col}"),
    .groups = "drop"
  )

# Join the sequencing-effort denominator (collapsed across genera, since the panel is at country-year, not country-year-genus)
effort_total <- effort_denominator %>%
  group_by(iso3, year) %>%
  summarise(n_isolates_any_source_all_genera = sum(n_isolates_any_source), .groups = "drop")

country_year_panel <- country_year_panel %>%
  left_join(effort_total, by = c("iso3", "year"))

out_path <- file.path(PATH_DATA_PROCESSED, "ncbi_country_year_panel.csv")
write_csv(country_year_panel, out_path)
message("\nSaved country-year panel: ", out_path, " (", nrow(country_year_panel), " country-year rows)")

# Step 8: Egypt-specific check
egypt_check <- country_year_panel %>% filter(iso3 == "EGY")
message("\nEgypt rows in the final analytic panel: ", nrow(egypt_check))
if (nrow(egypt_check) > 0) print(egypt_check) else {
  message("No Egypt isolates survived the aquaculture-source filter — check ",
          "'unresolved_countries' output above for an 'Egypt' spelling variant that ",
          "countrycode() might have missed, and check whether Egypt isolates in the ",
          "raw files simply don't have fish-related isolation source text.")
}

# Step 9: attrition summary table
attrition <- tibble(
  step = c("Total isolates (4 genera)", "Has resolvable country + year",
           "Isolation source is fish/aquaculture-specific"),
  n = c(n_step0_total, n_step1_has_country_year, n_step2_aquaculture)
)
write_csv(attrition, file.path(PATH_DATA_PROCESSED, "ncbi_attrition_for_figure1.csv"))
print(attrition)