# 67_gene_conservation_and_acquired_definitions.R
# Purpose: Define data-driven species-conserved AMR gene families and compute isolate-level carriage definitions.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(purrr)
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

MIN_GROUP_N          <- 20L
CONSERVED_THRESHOLDS <- c(0.80, 0.90, 0.95)
PRIMARY_THRESHOLD    <- 0.90
CONFIDENT_STATUS     <- c("COMPLETE", "POINT")
stopifnot(PRIMARY_THRESHOLD %in% CONSERVED_THRESHOLDS)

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

wilson <- function(x, n) {
  if (n == 0) return(c(NA_real_, NA_real_))
  as.numeric(suppressWarnings(prop.test(x, n, correct = FALSE))$conf.int)
}

gene_family <- function(g) {
  f <- str_replace(g, "[-_.]\\d+[A-Za-z]*(\\.\\d+)?$", "")
  f <- str_replace(f, "^(qnr[A-Z]+)\\d+$", "\\1")
  str_replace(f, "(-cr)\\d+$", "\\1")
}

classify_gene <- function(gene) {
  g <- str_to_lower(gene)
  case_when(
    str_detect(g, "^bla")               ~ "beta_lactam",
    str_detect(g, "^tet")               ~ "tetracycline",
    str_detect(g, "^sul")               ~ "sulfonamide",
    str_detect(g, "^(aac|aph|ant|aad)") ~ "aminoglycoside",
    str_detect(g, "^qnr")               ~ "quinolone",
    str_detect(g, "^(erm|mph|msr)")     ~ "macrolide",
    str_detect(g, "^(cat|floR|cml)")    ~ "phenicol",
    str_detect(g, "^(dfr)")             ~ "trimethoprim",
    TRUE                                ~ "other"
  )
}

parse_calls <- function(df, id_col) {
  df |>
    filter(!is_blank(amr)) |>
    mutate(id = .data[[id_col]]) |>
    transmute(id, organism_group, token = str_split(amr, ",")) |>
    unnest(token) |>
    mutate(
      token  = str_trim(token),
      gene   = str_replace(token, "=.*$", ""),
      status = if_else(str_detect(token, "="), str_replace(token, "^[^=]*=", ""), NA_character_),
      family = gene_family(gene)
    )
}

fs <- list.files(PATH_DATA_PROCESSED, pattern = "^ncbi_pathogendetection_.*_clean\\.csv$",
                 full.names = TRUE)
if (length(fs) == 0) stop("No clean genus files found in: ", PATH_DATA_PROCESSED)

all_rows <- bind_rows(lapply(fs, function(f) {
  g <- str_match(basename(f), "^ncbi_pathogendetection_(.*)_clean\\.csv$")[, 2]
  d <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(d)
  tibble(
    genus_file     = rep(g, nrow(d)),
    organism_group = d[[pick(nm, "organism")]],
    biosample      = d[[pick(nm, "^biosample$")]],
    amr            = d[[pick(nm, "^amr genotypes$")]]
  )
})) |> mutate(row_id = row_number())

calls_all <- parse_calls(all_rows, "row_id")
grp_n <- all_rows |> count(organism_group, name = "n_group")

cons <- calls_all |>
  distinct(id, organism_group, family) |>
  count(organism_group, family, name = "n_with") |>
  left_join(
    calls_all |>
      filter(status %in% CONFIDENT_STATUS) |>
      distinct(id, organism_group, family) |>
      count(organism_group, family, name = "n_confident"),
    by = c("organism_group", "family")
  ) |>
  mutate(n_confident = coalesce(n_confident, 0L)) |>
  left_join(grp_n, by = "organism_group") |>
  mutate(
    pct_any = round(100 * n_with / n_group, 1),
    pct_confident = round(100 * n_confident / n_group, 1)
  ) |>
  arrange(organism_group, desc(pct_any))

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)
write_csv(
  cons |> filter(pct_any >= 5, n_with >= 5),
  file.path(PATH_OUTPUTS, "Table_gene_conservation_by_species.csv")
)

iso_path <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
if (!file.exists(iso_path)) stop("Missing analytic isolate file: ", iso_path)

iso <- read_csv(iso_path, col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(
    any_resistance_gene          = as.logical(any_resistance_gene),
    any_resistance_gene_acquired = as.logical(any_resistance_gene_acquired),
    n_amr_genes                  = as.integer(n_amr_genes)
  ) |>
  left_join(
    all_rows |> distinct(biosample, .keep_all = TRUE) |> select(biosample, organism_group),
    by = c("BioSample" = "biosample")
  )

if (anyNA(iso$organism_group)) stop("Unmatched organism_group values for analytic BioSample IDs.")

small <- iso |>
  distinct(organism_group) |>
  left_join(grp_n, by = "organism_group") |>
  filter(n_group < MIN_GROUP_N)
if (nrow(small) > 0) {
  warning("Organism groups below MIN_GROUP_N in database: ",
          paste(small$organism_group, collapse = ", "))
}

iso_calls <- iso |>
  transmute(BioSample, organism_group, amr = `AMR genotypes`) |>
  parse_calls("BioSample") |>
  rename(BioSample = id) |>
  left_join(cons |> select(organism_group, family, pct_any), by = c("organism_group", "family"))

chk <- iso_calls |>
  count(BioSample, name = "n_tokens") |>
  right_join(iso |> select(BioSample, n_amr_genes), by = "BioSample") |>
  mutate(n_tokens = coalesce(n_tokens, 0L))
if (any(chk$n_tokens != chk$n_amr_genes)) {
  warning("Token count mismatch vs n_amr_genes for ", sum(chk$n_tokens != chk$n_amr_genes), " isolates.")
}

flag_one <- function(thr) {
  iso_calls |>
    mutate(
      conserved = coalesce(pct_any >= 100 * thr, FALSE),
      confident = status %in% CONFIDENT_STATUS
    ) |>
    group_by(BioSample) |>
    summarise(
      nc_any  = any(!conserved),
      nc_conf = any(!conserved & confident),
      .groups = "drop"
    ) |>
    rename_with(~ paste0(.x, "_", round(100 * thr)), c(nc_any, nc_conf))
}

flags <- reduce(lapply(CONSERVED_THRESHOLDS, flag_one), full_join, by = "BioSample")
iso2 <- iso |>
  left_join(flags, by = "BioSample") |>
  mutate(across(starts_with("nc_"), ~ coalesce(.x, FALSE)))

write_csv(
  iso2 |> select(BioSample, source_genus_query, organism_group, iso3, year,
                 any_resistance_gene, any_resistance_gene_acquired, starts_with("nc_")),
  file.path(PATH_DATA_PROCESSED, "ncbi_isolates_resistance_definitions.csv")
)

defs <- c(
  original_any      = "any_resistance_gene",
  original_acquired = "any_resistance_gene_acquired",
  setNames(paste0("nc_any_",  round(100 * CONSERVED_THRESHOLDS)),
           paste0("nonconserved_any_",  round(100 * CONSERVED_THRESHOLDS))),
  setNames(paste0("nc_conf_", round(100 * CONSERVED_THRESHOLDS)),
           paste0("nonconserved_confident_", round(100 * CONSERVED_THRESHOLDS)))
)

summ <- function(df, group_var = NULL) {
  bind_rows(lapply(names(defs), function(dn) {
    col <- defs[[dn]]
    g <- if (is.null(group_var)) {
      df |> mutate(.grp = "All isolates")
    } else {
      df |> mutate(.grp = .data[[group_var]])
    }
    g |>
      group_by(.grp) |>
      summarise(n = n(), x = sum(.data[[col]]), .groups = "drop") |>
      mutate(
        definition = dn,
        pct = round(100 * x / n, 1),
        ci_lo = round(100 * map2_dbl(x, n, ~ wilson(.x, .y)[1]), 1),
        ci_hi = round(100 * map2_dbl(x, n, ~ wilson(.x, .y)[2]), 1)
      )
  }))
}

out <- bind_rows(
  summ(iso2) |> mutate(level = "overall"),
  summ(iso2, "source_genus_query") |> mutate(level = "genus"),
  summ(iso2, "organism_group") |> mutate(level = "species")
) |>
  select(level, group = .grp, definition, n, x, pct, ci_lo, ci_hi)
write_csv(out, file.path(PATH_OUTPUTS, "Table_prevalence_by_definition.csv"))

gene_tab <- iso_calls |>
  left_join(iso |> select(BioSample, source_genus_query), by = "BioSample") |>
  group_by(source_genus_query, organism_group, family) |>
  summarise(
    n_isolates = n_distinct(BioSample),
    n_confident_calls = sum(status %in% CONFIDENT_STATUS),
    pct_of_species_in_database = first(pct_any),
    .groups = "drop"
  ) |>
  mutate(
    drug_class_rule = classify_gene(family),
    conserved_80 = coalesce(pct_of_species_in_database >= 80, FALSE),
    conserved_90 = coalesce(pct_of_species_in_database >= 90, FALSE),
    conserved_95 = coalesce(pct_of_species_in_database >= 95, FALSE)
  ) |>
  arrange(source_genus_query, organism_group, desc(n_isolates))
write_csv(gene_tab, file.path(PATH_OUTPUTS, "Table_gene_classification_by_species.csv"))