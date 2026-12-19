# 74_submitter_campaign_dependence.R
# Purpose: Assess submitter-level campaign dependence via LOO Firth models, Mantel-Haenszel period tests, and China shrimp year trends.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(purrr)
  library(logistf)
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

MIN_SIDE   <- 100L
TOP_N_QUIN <- 8L
PAT_CARB   <- "bla(NDM(-\\d+)?|VIM(-\\d+)?|IMP(-\\d+)?|KPC(-\\d+)?|OXA-48|OXA-181|OXA-232|OXA-204|OXA-244|OXA-162)(=|\\b)"
PAT_CEPH   <- "bla(CTX-M(-\\d+)?|VEB(-\\d+)?|PER(-\\d+)?|GES(-\\d+)?|CMY(-\\d+)?|DHA(-\\d+)?|FOX(-\\d+)?|ACT(-\\d+)?|MIR(-\\d+)?)(=|\\b)"

wilson <- function(x, n) {
  if (n == 0) return(c(NA_real_, NA_real_))
  as.numeric(suppressWarnings(prop.test(x, n, correct = FALSE))$conf.int)
}

rng_min <- function(x) if (all(is.na(x))) NA_integer_ else as.integer(min(x, na.rm = TRUE))
rng_max <- function(x) if (all(is.na(x))) NA_integer_ else as.integer(max(x, na.rm = TRUE))

pick <- function(nms, pattern) {
  hit <- nms[str_detect(nms, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) NA_character_ else hit[1]
}

iso_path  <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
meta_path <- file.path(PATH_DATA_RAW, "ncbi_biosample_analytic_isolates.csv")
if (!file.exists(iso_path))  stop("Missing analytic isolate file: ", iso_path)
if (!file.exists(meta_path)) stop("Missing BioSample metadata file: ", meta_path)

iso  <- read_csv(iso_path, col_types = cols(.default = "c"), show_col_types = FALSE)
meta <- read_csv(meta_path, col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(collection_year = suppressWarnings(as.integer(str_extract(collection_date, "^\\d{4}")))) |>
  select(biosample_accession, collection_year, submitter, bioproject)

toks <- map(iso$`AMR genotypes`, function(s) {
  if (is.na(s) || s == "") character(0) else str_trim(str_split(s, ",")[[1]])
})

fs <- list.files(PATH_DATA_PROCESSED, pattern = "^ncbi_pathogendetection_.*_clean\\.csv$",
                 full.names = TRUE)
if (length(fs) == 0) stop("No clean genus files found in: ", PATH_DATA_PROCESSED)

lookup <- bind_rows(lapply(fs, function(f) {
  x <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(x)
  tibble(
    biosample      = x[[pick(nm, "^biosample$")]],
    organism_group = x[[pick(nm, "organism")]],
    .groups        = NULL
  )
})) |>
  filter(biosample %in% iso$BioSample) |>
  distinct(biosample, .keep_all = TRUE)

d <- iso |>
  left_join(meta, by = c("BioSample" = "biosample_accession")) |>
  left_join(lookup, by = c("BioSample" = "biosample")) |>
  mutate(
    creation_year  = as.integer(year),
    submitter_norm = str_to_lower(str_squish(str_replace(coalesce(submitter, "unknown"), ",.*$", ""))),
    china          = if_else(iso3 == "CHN", "China", "Other countries"),
    shrimp         = if_else(str_detect(coalesce(str_to_lower(`Isolation source`), ""), "shrimp|prawn"),
                             "shrimp", "other"),
    carb           = map_lgl(toks, ~ any(str_detect(.x, PAT_CARB))),
    ceph           = map_lgl(toks, ~ any(str_detect(.x, PAT_CEPH))),
    quin           = as.logical(has_quinolone_acquired)
  )

top2 <- names(sort(table(d$organism_group), decreasing = TRUE))[1:2]
d <- d |>
  mutate(
    taxon4 = case_when(
      organism_group %in% top2 ~ organism_group,
      source_genus_query == "Vibrio" ~ "Other Vibrio",
      TRUE ~ "Non-Vibrio genera"
    ),
    taxon4 = relevel(factor(taxon4), ref = top2[1]),
    year_c = collection_year - mean(collection_year, na.rm = TRUE)
  )

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Submitter summary ----
sub <- d |>
  group_by(submitter_norm) |>
  summarise(
    isolates       = n(),
    carb_positive  = sum(carb),
    quin_positive  = sum(quin, na.rm = TRUE),
    ceph_positive  = sum(ceph),
    pct_shrimp     = round(100 * mean(shrimp == "shrimp"), 1),
    countries      = paste(sort(unique(iso3)), collapse = ";"),
    collection_min = rng_min(collection_year),
    collection_max = rng_max(collection_year),
    .groups        = "drop"
  ) |>
  arrange(desc(carb_positive), desc(isolates))
write_csv(sub, file.path(PATH_OUTPUTS, "Table_submitter_dependence.csv"))

top_carb <- sub |> filter(carb_positive > 0) |> arrange(desc(carb_positive)) |> pull(submitter_norm)
top_quin <- sub |> arrange(desc(quin_positive)) |> slice_head(n = TOP_N_QUIN) |> pull(submitter_norm)

# ---- 2. Leave-submitter-out Firth models ----
fit_year <- function(df, outcome, label) {
  dm <- df |>
    filter(!is.na(year_c), !is.na(.data[[outcome]])) |>
    mutate(y = as.integer(.data[[outcome]])) |>
    droplevels()
  if (sum(dm$y) < 3) {
    return(tibble(
      outcome = outcome, scenario = label, OR_per_year = NA_real_,
      ci_lo = NA_real_, ci_hi = NA_real_, p = NA_real_,
      n = nrow(dm), events = sum(dm$y), note = "fewer than 3 events"
    ))
  }
  fit <- tryCatch(
    logistf(y ~ year_c + taxon4, data = dm,
            control = logistf.control(maxit = 500),
            plcontrol = logistpl.control(maxit = 500)),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(tibble(
      outcome = outcome, scenario = label, OR_per_year = NA_real_,
      ci_lo = NA_real_, ci_hi = NA_real_, p = NA_real_,
      n = nrow(dm), events = sum(dm$y), note = "fit failed"
    ))
  }
  tibble(
    outcome = outcome, scenario = label,
    OR_per_year = exp(fit$coefficients["year_c"]),
    ci_lo = exp(fit$ci.lower["year_c"]),
    ci_hi = exp(fit$ci.upper["year_c"]),
    p = fit$prob["year_c"],
    n = nrow(dm), events = sum(dm$y), note = NA_character_
  )
}

loso <- bind_rows(
  fit_year(d, "carb", "all isolates"),
  map_dfr(top_carb, ~ fit_year(d |> filter(submitter_norm != .x), "carb",
                               paste("without", str_trunc(.x, 40)))),
  fit_year(d |> filter(!submitter_norm %in% top_carb[seq_len(min(2L, length(top_carb)))]),
           "carb", "without top 2 positive submitters"),
  fit_year(d, "quin", "all isolates"),
  map_dfr(top_quin, ~ fit_year(d |> filter(submitter_norm != .x), "quin",
                               paste("without", str_trunc(.x, 40)))),
  fit_year(d |> filter(!submitter_norm %in% top_quin[seq_len(min(2L, length(top_quin)))]),
           "quin", "without top 2 qnr submitters")
)
write_csv(loso, file.path(PATH_OUTPUTS, "Table_submitter_loo.csv"))

# ---- 3 and 4. Cut-point scan and Mantel-Haenszel period comparison ----
best_cut <- function(df, outcome) {
  dd <- df |> filter(!is.na(collection_year))
  yrs <- sort(unique(dd$collection_year))
  res <- map_dfr(yrs[-1], function(cut) {
    a <- dd$collection_year < cut
    n1 <- sum(a)
    n2 <- sum(!a)
    if (n1 < MIN_SIDE || n2 < MIN_SIDE) return(NULL)
    x1 <- sum(dd[[outcome]][a], na.rm = TRUE)
    x2 <- sum(dd[[outcome]][!a], na.rm = TRUE)
    tibble(cut = cut, n1 = n1, x1 = x1, n2 = n2, x2 = x2,
           p = fisher.test(matrix(c(x2, n2 - x2, x1, n1 - x1), 2))$p.value)
  })
  if (nrow(res) == 0) NA_integer_ else res$cut[which.min(res$p)]
}

mh_test <- function(df, outcome, cut, label) {
  st <- df |>
    filter(!is.na(collection_year)) |>
    mutate(after = collection_year >= cut) |>
    group_by(submitter_norm) |>
    summarise(
      n_before = sum(!after),
      x_before = sum(.data[[outcome]][!after], na.rm = TRUE),
      n_after  = sum(after),
      x_after  = sum(.data[[outcome]][after], na.rm = TRUE),
      .groups  = "drop"
    ) |>
    filter(n_before > 0, n_after > 0)
  tot <- df |>
    filter(!is.na(collection_year)) |>
    summarise(n = n(), x = sum(.data[[outcome]], na.rm = TRUE))
  
  out <- tibble(
    outcome = outcome, scenario = label, cut_from = cut,
    submitters_spanning_both_periods = nrow(st),
    events_in_spanning_submitters = sum(st$x_before + st$x_after),
    events_total = tot$x, MH_OR = NA_real_, ci_lo = NA_real_,
    ci_hi = NA_real_, p = NA_real_
  )
  if (!is.na(cut) && nrow(st) >= 1 && out$events_in_spanning_submitters > 0) {
    a  <- st$x_after
    b  <- st$n_after - st$x_after
    c0 <- st$x_before
    d0 <- st$n_before - st$x_before
    n  <- a + b + c0 + d0
    R  <- sum(a * d0 / n)
    S  <- sum(b * c0 / n)
    if (S > 0 && R > 0) {
      P   <- (a + d0) / n
      Q   <- (b + c0) / n
      v   <- sum(P * a * d0 / n) / (2 * R^2) +
        sum(P * b * c0 / n + Q * a * d0 / n) / (2 * R * S) +
        sum(Q * b * c0 / n) / (2 * S^2)
      E   <- (a + b) * (a + c0) / n
      V   <- (a + b) * (c0 + d0) * (a + c0) * (b + d0) / (n^2 * (n - 1))
      chi <- (sum(a) - sum(E))^2 / sum(V)
      out$MH_OR <- R / S
      out$ci_lo <- exp(log(R / S) - 1.96 * sqrt(v))
      out$ci_hi <- exp(log(R / S) + 1.96 * sqrt(v))
      out$p     <- pchisq(chi, 1, lower.tail = FALSE)
    }
  }
  out
}

d_quin <- d |> mutate(quin_i = as.integer(quin))
cut_carb <- best_cut(d, "carb")
cut_quin <- best_cut(d_quin, "quin_i")

within <- bind_rows(
  mh_test(d, "carb", cut_carb, "all submitters"),
  mh_test(d |> filter(!submitter_norm %in% top_carb[seq_len(min(2L, length(top_carb)))]),
          "carb", cut_carb, "without top 2 positive submitters"),
  mh_test(d_quin, "quin_i", cut_quin, "all submitters"),
  mh_test(d_quin |> filter(!submitter_norm %in% top_quin[seq_len(min(2L, length(top_quin)))]),
          "quin_i", cut_quin, "without top 2 qnr submitters")
)
write_csv(within, file.path(PATH_OUTPUTS, "Table_within_submitter_period_test.csv"))

# ---- 5. Shrimp-associated isolates from China by collection year ----
sc <- d |>
  filter(china == "China", shrimp == "shrimp", !is.na(collection_year)) |>
  group_by(collection_year) |>
  summarise(
    isolates      = n(),
    carb_positive = sum(carb),
    submitters    = n_distinct(submitter_norm),
    pct_vp        = round(100 * mean(organism_group == "Vibrio parahaemolyticus"), 1),
    .groups       = "drop"
  ) |>
  mutate(
    pct   = round(100 * carb_positive / isolates, 1),
    ci_lo = round(100 * map2_dbl(carb_positive, isolates, ~ wilson(.x, .y)[1]), 1),
    ci_hi = round(100 * map2_dbl(carb_positive, isolates, ~ wilson(.x, .y)[2]), 1)
  )
write_csv(sc, file.path(PATH_OUTPUTS, "Table_carbapenemase_shrimp_china_by_year.csv"))