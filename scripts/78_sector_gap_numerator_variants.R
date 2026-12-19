# 78_sector_gap_numerator_variants.R
# Recompute sector gap summaries, binomial under-representation tests, and weighted missed record profiles across keyword numerator variants.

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
SCRIPT10_EXTRA_TERMS  <- c("gills", "fry", "fingerling", "Oreochromis", "Clarias", "Tilapia")
STRICT_TERMS          <- unique(c(AQUACULTURE_KEYWORDS, SCRIPT10_EXTRA_TERMS))
SHELLFISH_TERMS       <- c("oyster", "clam", "mussel", "scallop", "abalone", "cockle",
                           "crab", "lobster", "crayfish", "squid", "cucumber", "bivalve", "mollus")
ENV_TERMS             <- c("seawater", "marine")

pick <- function(nms, pattern) {
  hit <- nms[str_detect(nms, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) NA_character_ else hit[1]
}

vocab_path <- file.path(PROJECT_ROOT, "Data", "reference", "validation_candidate_vocabulary.csv")
if (!file.exists(vocab_path)) stop("Missing candidate vocabulary file: ", vocab_path)
vocab <- read_csv(vocab_path, show_col_types = FALSE)$term
vocab_animal <- setdiff(vocab, c(SHELLFISH_TERMS, ENV_TERMS))

frame <- bind_rows(lapply(TARGET_GENERA, function(g) {
  f <- file.path(PATH_DATA_PROCESSED, paste0("ncbi_pathogendetection_", g, "_clean.csv"))
  if (!file.exists(f)) stop("Missing clean genus file: ", f)
  x <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(x)
  tibble(
    genus_file       = rep(g, nrow(x)),
    organism_group   = x[[pick(nm, "organism")]],
    biosample        = x[[pick(nm, "^biosample$")]],
    location         = x[[pick(nm, "^location$")]],
    create_date      = x[[pick(nm, "^create date$")]],
    isolation_source = x[[pick(nm, "^isolation source$")]],
    .groups          = NULL
  )
})) |>
  mutate(
    iso3 = countrycode(str_trim(str_split_fixed(location, ":", 2)[, 1]),
                       "country.name", "iso3c", warn = FALSE),
    year = as.integer(str_extract(create_date, "^\\d{4}"))
  ) |>
  filter(!is.na(iso3), !is.na(year), year >= STUDY_START_YEAR, year <= STUDY_END_YEAR)

src <- str_to_lower(frame$isolation_source)
hit <- function(terms) {
  !is.na(src) & str_detect(src, str_to_lower(paste(terms, collapse = "|")))
}

iso_path <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
if (!file.exists(iso_path)) stop("Missing analytic isolate file: ", iso_path)
iso <- read_csv(iso_path, col_select = BioSample, col_types = cols(.default = "c"),
                show_col_types = FALSE)

frame <- frame |>
  mutate(
    v_strict       = hit(STRICT_TERMS),
    v_broad        = v_strict | hit(vocab),
    v_broad_animal = v_strict | hit(vocab_animal),
    d2             = genus_file != HUMAN_DOMINATED_GENUS & organism_group != HUMAN_ENTERIC_GROUP
  )

if (sum(frame$v_strict) != nrow(iso) ||
    !all(iso$BioSample %in% frame$biosample[frame$v_strict])) {
  stop("Strict filter mismatch: expected ", nrow(iso), ", matched ", sum(frame$v_strict), ".")
}

variants <- c(strict = "v_strict", broad = "v_broad", broad_animal = "v_broad_animal")

boot_ci <- function(z, B) {
  n <- length(z)
  if (n < 2) return(c(NA_real_, NA_real_))
  as.numeric(quantile(replicate(B, mean(z[sample.int(n, n, replace = TRUE)])), c(0.025, 0.975)))
}

set.seed(20260707)

summ <- bind_rows(lapply(names(variants), function(vn) {
  ct <- frame |>
    filter(d2) |>
    group_by(iso3) |>
    summarise(n = n(), x = sum(.data[[variants[[vn]]]]), .groups = "drop")
  bind_rows(lapply(THRESHOLDS, function(T_min) {
    k  <- ct |> filter(n >= T_min)
    z  <- k$x == 0
    ci <- boot_ci(z, B_BOOT)
    tibble(
      variant                  = vn,
      min_isolates             = T_min,
      countries_any            = nrow(ct),
      countries_with_numerator = sum(ct$x > 0),
      countries_at_threshold   = nrow(k),
      zero_numerator           = sum(z),
      pct_zero                 = round(100 * mean(z), 1),
      ci_lo                    = round(100 * ci[1], 1),
      ci_hi                    = round(100 * ci[2], 1),
      numerator_isolates       = sum(ct$x),
      d2_isolates              = sum(ct$n)
    )
  }))
}))

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)
write_csv(summ, file.path(PATH_OUTPUTS, "Table_sector_gap_variants_summary.csv"))

cty <- frame |>
  filter(d2) |>
  group_by(iso3) |>
  summarise(
    n              = n(),
    x_strict       = sum(v_strict),
    x_broad        = sum(v_broad),
    x_broad_animal = sum(v_broad_animal),
    .groups        = "drop"
  ) |>
  mutate(country = countrycode(iso3, "iso3c", "country.name", warn = FALSE))

below <- function(df, xcol, exclude_china = FALSE) {
  tot_n <- sum(df$n)
  tot_x <- sum(df[[xcol]])
  chn_n <- sum(df$n[df$iso3 == "CHN"])
  chn_x <- sum(df[[xcol]][df$iso3 == "CHN"])
  p0 <- (tot_x - df[[xcol]] - if (exclude_china) ifelse(df$iso3 == "CHN", 0, chn_x) else 0) /
    (tot_n - df$n - if (exclude_china) ifelse(df$iso3 == "CHN", 0, chn_n) else 0)
  p <- pmap_dbl(list(df[[xcol]], df$n, p0), function(a, n_i, p_i) {
    if (is.na(p_i) || p_i <= 0 || p_i >= 1) NA_real_ else
      binom.test(a, n_i, p = p_i, alternative = "less")$p.value
  })
  elig <- df$n >= PRIMARY_THRESHOLD
  adj  <- rep(NA_real_, nrow(df))
  adj[elig] <- p.adjust(p[elig], "BH")
  !is.na(adj) & adj < 0.05
}

for (vn in names(variants)) {
  xc <- paste0("x_", vn)
  cty[[paste0("below_", vn)]] <- below(cty, xc)
  cty[[paste0("below_", vn, "_poolNoChina")]] <- below(cty, xc, exclude_china = TRUE)
}

cty <- cty |> arrange(desc(n))
write_csv(cty, file.path(PATH_OUTPUTS, "Table_sector_gap_variants_country.csv"))

vl_path <- file.path(PATH_OUTPUTS, "Validation_final_labels.csv")
if (!file.exists(vl_path)) stop("Missing validation labels file: ", vl_path)
vl <- read_csv(vl_path, show_col_types = FALSE) |>
  mutate(
    strict_hit = as.logical(strict_hit),
    weight     = as.numeric(weight),
    src        = str_to_lower(coalesce(isolation_source, "")),
    shellfish  = str_detect(src, paste(SHELLFISH_TERMS, collapse = "|"))
  )

comp_fun <- function(d, target) {
  m <- d |> filter(!strict_hit, consensus_extended %in% target)
  tibble(
    missed_total     = sum(m$weight),
    missed_shellfish = sum(m$weight[m$shellfish]),
    pct_shellfish    = if (sum(m$weight) == 0) NA_real_ else 100 * sum(m$weight[m$shellfish]) / sum(m$weight)
  )
}

grp <- split(seq_len(nrow(vl)), paste(vl$tax_group, vl$stratum))
tg  <- list(
  aquatic_animal_related = c("F", "A"),
  any_seafood_or_aquatic = c("F", "A", "R")
)

comp <- bind_rows(lapply(names(tg), function(tn) {
  est <- comp_fun(vl, tg[[tn]])
  bs <- bind_rows(
    replicate(
      B_BOOT,
      comp_fun(vl[unlist(lapply(grp, function(i) i[sample.int(length(i), length(i), TRUE)])), ], tg[[tn]]),
      simplify = FALSE
    )
  )
  tibble(
    target           = tn,
    missed_records   = round(est$missed_total),
    missed_ci_lo     = round(quantile(bs$missed_total, 0.025, na.rm = TRUE)),
    missed_ci_hi     = round(quantile(bs$missed_total, 0.975, na.rm = TRUE)),
    pct_shellfish    = round(est$pct_shellfish, 1),
    pct_shellfish_lo = round(quantile(bs$pct_shellfish, 0.025, na.rm = TRUE), 1),
    pct_shellfish_hi = round(quantile(bs$pct_shellfish, 0.975, na.rm = TRUE), 1)
  )
}))
write_csv(comp, file.path(PATH_OUTPUTS, "Table_missed_records_composition.csv"))