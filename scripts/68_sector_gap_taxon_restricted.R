# 68_sector_gap_taxon_restricted.R
# Purpose: Recompute aquaculture surveillance-gap metrics using taxon-restricted denominators, exact binomial tests, and FAO cross-checks.

suppressPackageStartupMessages({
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

THRESHOLDS            <- c(5L, 10L, 25L, 50L)
PRIMARY_THRESHOLD     <- 10L
B_BOOT                <- 2000L
HUMAN_DOMINATED_GENUS <- "Streptococcus"
HUMAN_ENTERIC_GROUP   <- "Vibrio cholerae"
AQUATIC_STREP_GROUP   <- "Streptococcus iniae"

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

boot_ci <- function(zero_vec, B) {
  n <- length(zero_vec)
  if (n < 2) return(c(NA_real_, NA_real_))
  b <- replicate(B, mean(zero_vec[sample.int(n, n, replace = TRUE)]))
  as.numeric(quantile(b, c(0.025, 0.975)))
}

frame <- bind_rows(lapply(TARGET_GENERA, function(g) {
  f <- file.path(PATH_DATA_PROCESSED, paste0("ncbi_pathogendetection_", g, "_clean.csv"))
  if (!file.exists(f)) stop("Missing genus file: ", f)
  d <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(d)
  tibble(
    genus_file       = rep(g, nrow(d)),
    organism_group   = d[[pick(nm, "organism")]],
    biosample        = d[[pick(nm, "^biosample$")]],
    location         = d[[pick(nm, "^location$")]],
    create_date      = d[[pick(nm, "^create date$")]],
    isolation_source = d[[pick(nm, "^isolation source$")]],
    .groups          = NULL
  )
})) |>
  mutate(
    country_text = str_trim(str_split_fixed(location, ":", 2)[, 1]),
    iso3 = countrycode(country_text, origin = "country.name", destination = "iso3c", warn = FALSE),
    year = as.integer(str_extract(create_date, "^\\d{4}"))
  )

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)

unm <- frame |>
  filter(
    is.na(iso3), !is.na(country_text), country_text != "",
    !is.na(year), year >= STUDY_START_YEAR, year <= STUDY_END_YEAR
  ) |>
  count(country_text, sort = TRUE)
write_csv(unm, file.path(PATH_OUTPUTS, "unmatched_location_strings_sector_gap.csv"))

iso_path <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
if (!file.exists(iso_path)) stop("Missing analytic isolate file: ", iso_path)
iso <- read_csv(iso_path, col_select = BioSample, col_types = cols(.default = "c"),
                show_col_types = FALSE)

frame <- frame |>
  filter(!is.na(iso3), !is.na(year), year >= STUDY_START_YEAR, year <= STUDY_END_YEAR) |>
  mutate(
    is_aq = biosample %in% iso$BioSample,
    informative = !is_blank(isolation_source)
  )

if (sum(frame$is_aq) != nrow(iso)) {
  stop("Aquaculture flag mismatch: expected ", nrow(iso), " isolates, matched ", sum(frame$is_aq), ".")
}

frame <- frame |>
  mutate(
    d0 = TRUE,
    d1 = genus_file != HUMAN_DOMINATED_GENUS,
    d2 = d1 & organism_group != HUMAN_ENTERIC_GROUP,
    d3 = d2 | organism_group == AQUATIC_STREP_GROUP,
    d4 = d2 & informative
  )

set_labels <- c(
  d0 = "All four genera, any source (original)",
  d1 = "Aeromonas, Edwardsiella, Vibrio",
  d2 = "d1 without Vibrio cholerae (primary)",
  d3 = "d2 plus Streptococcus iniae",
  d4 = "d2, informative isolation source only"
)

country_tab <- function(df, flag) {
  df |>
    filter(.data[[flag]]) |>
    group_by(iso3) |>
    summarise(n = n(), aq = sum(is_aq), n_informative = sum(informative), .groups = "drop")
}

set.seed(20260707)
summ <- bind_rows(lapply(names(set_labels), function(fl) {
  ct <- country_tab(frame, fl)
  bind_rows(lapply(THRESHOLDS, function(T_min) {
    k <- ct |> filter(n >= T_min)
    z <- k$aq == 0
    ci <- boot_ci(z, B_BOOT)
    tibble(
      set = fl,
      set_label = set_labels[[fl]],
      min_isolates = T_min,
      countries_any = nrow(ct),
      countries_at_threshold = nrow(k),
      zero_aquaculture = sum(z),
      pct_zero = round(100 * mean(z), 1),
      ci_lo = round(100 * ci[1], 1),
      ci_hi = round(100 * ci[2], 1),
      isolates_in_set = sum(ct$n),
      aquaculture_in_set = sum(ct$aq)
    )
  }))
}))
write_csv(summ, file.path(PATH_OUTPUTS, "Table_sector_gap_summary_by_set_threshold.csv"))

ct2 <- country_tab(frame, "d2")
tot_n <- sum(ct2$n)
tot_aq <- sum(ct2$aq)

ct2 <- ct2 |>
  mutate(
    share_pct = round(100 * aq / n, 1),
    ci_lo = round(100 * map2_dbl(aq, n, ~ wilson(.x, .y)[1]), 1),
    ci_hi = round(100 * map2_dbl(aq, n, ~ wilson(.x, .y)[2]), 1),
    pooled_other = (tot_aq - aq) / (tot_n - n),
    p_below = pmap_dbl(list(aq, n, pooled_other), function(a, n_, p0) {
      if (is.na(p0) || p0 <= 0 || p0 >= 1) NA_real_ else
        binom.test(a, n_, p = p0, alternative = "less")$p.value
    }),
    informative_pct = round(100 * n_informative / n, 1),
    country = countrycode(iso3, "iso3c", "country.name", warn = FALSE),
    eligible_test = n >= PRIMARY_THRESHOLD,
    p_adj_bh = NA_real_
  )
ct2$p_adj_bh[ct2$eligible_test] <- p.adjust(ct2$p_below[ct2$eligible_test], method = "BH")
ct2 <- ct2 |>
  mutate(significantly_below = !is.na(p_adj_bh) & p_adj_bh < 0.05) |>
  arrange(desc(n))
write_csv(ct2, file.path(PATH_OUTPUTS, "Table_sector_gap_country_d2.csv"))

gen_sets <- frame |> filter(d2) |> distinct(genus_file) |> pull(genus_file)
gen_tab <- bind_rows(lapply(gen_sets, function(g) {
  ct <- frame |>
    filter(d2, genus_file == g) |>
    group_by(iso3) |>
    summarise(n = n(), aq = sum(is_aq), .groups = "drop")
  bind_rows(lapply(THRESHOLDS, function(T_min) {
    k <- ct |> filter(n >= T_min)
    z <- k$aq == 0
    ci <- boot_ci(z, B_BOOT)
    tibble(
      genus = g,
      min_isolates = T_min,
      countries_any = nrow(ct),
      countries_at_threshold = nrow(k),
      zero_aquaculture = sum(z),
      pct_zero = round(100 * mean(z), 1),
      ci_lo = round(100 * ci[1], 1),
      ci_hi = round(100 * ci[2], 1),
      isolates = sum(ct$n),
      aquaculture = sum(ct$aq)
    )
  }))
}))
write_csv(gen_tab, file.path(PATH_OUTPUTS, "Table_sector_gap_genus_specific.csv"))

fao_path <- file.path(PATH_DATA_PROCESSED, "fishstat_country_year_panel.csv")
if (!file.exists(fao_path)) stop("Missing FAO panel file: ", fao_path)
fao <- read_csv(fao_path, show_col_types = FALSE) |>
  group_by(iso3) |>
  summarise(mean_production_t = mean(total_aquaculture_production, na.rm = TRUE), .groups = "drop")

fx <- fao |>
  left_join(ct2 |> select(iso3, n, aq, share_pct), by = "iso3") |>
  mutate(
    n = coalesce(n, 0L),
    aq = coalesce(aq, 0L),
    country = countrycode(iso3, "iso3c", "country.name", warn = FALSE)
  ) |>
  arrange(desc(mean_production_t))

sp <- fx |> filter(n >= 5)
sp_out <- if (nrow(sp) >= 5) {
  ct_s <- suppressWarnings(cor.test(sp$mean_production_t, sp$aq / sp$n, method = "spearman", exact = FALSE))
  tibble(n_countries = nrow(sp), rho = unname(ct_s$estimate), p = ct_s$p.value)
} else {
  tibble(n_countries = nrow(sp), rho = NA_real_, p = NA_real_)
}
write_csv(fx |> cross_join(sp_out), file.path(PATH_OUTPUTS, "Table_sector_gap_fao_spearman.csv"))