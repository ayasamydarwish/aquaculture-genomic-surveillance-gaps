# 70_temporal_and_carbapenemase_robustness.R
# Purpose: Re-evaluate temporal trends on BioSample collection year and test carbapenemase robustness via cut-point scans, Firth models, LOO, resampling, and GLMM.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(purrr)
  library(logistf)
  library(glmmTMB)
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

MIN_SIDE      <- 100L
B_PERM        <- 5000L
R_REP         <- 200L
CONFIDENT_RE  <- "=(COMPLETE|POINT)$"

PAT <- list(
  carbapenemase = "bla(NDM(-\\d+)?|VIM(-\\d+)?|IMP(-\\d+)?|KPC(-\\d+)?|OXA-48|OXA-181|OXA-232|OXA-204|OXA-244|OXA-162)(=|\\b)",
  esbl_ampc     = "bla(CTX-M(-\\d+)?|VEB(-\\d+)?|PER(-\\d+)?|GES(-\\d+)?|CMY(-\\d+)?|DHA(-\\d+)?|FOX(-\\d+)?|ACT(-\\d+)?|MIR(-\\d+)?)(=|\\b)"
)

wilson <- function(x, n) {
  if (n == 0) return(c(NA_real_, NA_real_))
  as.numeric(suppressWarnings(prop.test(x, n, correct = FALSE))$conf.int)
}

pick <- function(nms, pattern) {
  hit <- nms[str_detect(nms, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) NA_character_ else hit[1]
}

iso_path  <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
meta_path <- file.path(PATH_DATA_RAW, "ncbi_biosample_analytic_isolates.csv")
if (!file.exists(iso_path))  stop("Missing analytic isolate file: ", iso_path)
if (!file.exists(meta_path)) stop("Missing BioSample metadata file: ", meta_path)

iso <- read_csv(iso_path, col_types = cols(.default = "c"), show_col_types = FALSE)
meta <- read_csv(meta_path, col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(
    collection_year = suppressWarnings(as.integer(str_extract(collection_date, "^\\d{4}"))),
    submission_year = suppressWarnings(as.integer(str_extract(submission_date, "^\\d{4}")))
  ) |>
  select(biosample_accession, collection_date, collection_year, submission_year,
         host, submitter, bioproject)

fs <- list.files(PATH_DATA_PROCESSED, pattern = "^ncbi_pathogendetection_.*_clean\\.csv$",
                 full.names = TRUE)
if (length(fs) == 0) stop("No clean genus files found in: ", PATH_DATA_PROCESSED)

lookup <- bind_rows(lapply(fs, function(f) {
  d <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(d)
  tibble(
    biosample      = d[[pick(nm, "^biosample$")]],
    organism_group = d[[pick(nm, "organism")]],
    snp_cluster    = d[[pick(nm, "^snp cluster$")]],
    assembly       = d[[pick(nm, "^assembly$")]],
    .groups        = NULL
  )
})) |>
  filter(biosample %in% iso$BioSample) |>
  distinct(biosample, .keep_all = TRUE)

toks <- map(iso$`AMR genotypes`, function(s) {
  if (is.na(s) || s == "") character(0) else str_trim(str_split(s, ",")[[1]])
})
flag <- function(pat, conf = FALSE) {
  map_lgl(toks, function(t) {
    h <- str_detect(t, pat)
    if (conf) h <- h & str_detect(t, CONFIDENT_RE)
    any(h)
  })
}

d <- iso |>
  left_join(meta, by = c("BioSample" = "biosample_accession")) |>
  left_join(lookup, by = c("BioSample" = "biosample")) |>
  mutate(
    creation_year = as.integer(year),
    source_text   = str_to_lower(`Isolation source`),
    china         = if_else(iso3 == "CHN", "China", "Other countries"),
    shrimp        = if_else(str_detect(coalesce(source_text, ""), "shrimp|prawn"), "shrimp", "other"),
    quin          = as.logical(has_quinolone_acquired),
    cluster_key   = if_else(is.na(snp_cluster) | snp_cluster == "", BioSample, snp_cluster),
    carb          = flag(PAT$carbapenemase),
    carb_conf     = flag(PAT$carbapenemase, TRUE),
    ceph          = flag(PAT$esbl_ampc),
    carb_calls    = map_chr(toks, function(t) paste(t[str_detect(t, PAT$carbapenemase)], collapse = "; "))
  )

top2 <- names(sort(table(d$organism_group), decreasing = TRUE))[1:2]
yr_mean <- mean(d$collection_year, na.rm = TRUE)
d <- d |>
  mutate(
    taxon4 = case_when(
      organism_group %in% top2 ~ organism_group,
      source_genus_query == "Vibrio" ~ "Other Vibrio",
      TRUE ~ "Non-Vibrio genera"
    ),
    taxon4 = relevel(factor(taxon4), ref = top2[1]),
    china  = relevel(factor(china), ref = "Other countries"),
    shrimp = relevel(factor(shrimp), ref = "other"),
    year_c = collection_year - yr_mean,
    quin_i = quin
  )

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)

cmp <- d |> count(creation_year, collection_year) |> filter(!is.na(creation_year))
write_csv(cmp, file.path(PATH_OUTPUTS, "Table_collection_vs_creation_year.csv"))

cov <- d |>
  filter(!is.na(collection_year)) |>
  group_by(collection_year) |>
  summarise(
    isolates = n(),
    countries = n_distinct(iso3),
    bioprojects = n_distinct(bioproject),
    pct_china = round(100 * mean(iso3 == "CHN"), 1),
    carbapenemase = sum(carb),
    .groups = "drop"
  )
write_csv(cov, file.path(PATH_OUTPUTS, "Table_coverage_by_collection_year.csv"))

pos <- d |>
  filter(carb) |>
  transmute(
    BioSample, Assembly = assembly, species = organism_group, country_iso3 = iso3,
    creation_year, collection_year, isolation_source = `Isolation source`, host,
    carbapenemase_calls = carb_calls, snp_cluster, submitter, bioproject
  ) |>
  arrange(collection_year, country_iso3)
write_csv(pos, file.path(PATH_OUTPUTS, "Table_carbapenemase_positive_isolates.csv"))

scan_cuts <- function(df, yvar) {
  df <- df |> filter(!is.na(.data[[yvar]]))
  yrs <- sort(unique(df[[yvar]]))
  map_dfr(yrs[-1], function(cut) {
    a <- df[[yvar]] < cut
    n1 <- sum(a)
    n2 <- sum(!a)
    if (n1 < MIN_SIDE || n2 < MIN_SIDE) return(NULL)
    x1 <- sum(df$carb[a])
    x2 <- sum(df$carb[!a])
    ft <- fisher.test(matrix(c(x2, n2 - x2, x1, n1 - x1), 2))
    tibble(
      year_variable = yvar, cut_from = cut, n_before = n1, x_before = x1,
      pct_before = round(100 * x1 / n1, 2), n_after = n2, x_after = x2,
      pct_after = round(100 * x2 / n2, 2), OR = unname(ft$estimate), p = ft$p.value
    )
  })
}

scan_coll <- scan_cuts(d, "collection_year")
scan_crea <- scan_cuts(d, "creation_year")
scan_all  <- bind_rows(scan_coll, scan_crea)
write_csv(scan_all, file.path(PATH_OUTPUTS, "Table_carbapenemase_cutpoint_scan.csv"))

perm_test <- function(df, yvar, cuts) {
  df <- df |> filter(!is.na(.data[[yvar]]))
  idx <- split(seq_len(nrow(df)), df$iso3)
  minp_fun <- function(y) {
    min(map_dbl(cuts, function(cut) {
      a <- y < cut
      x1 <- sum(df$carb[a]); n1 <- sum(a)
      x2 <- sum(df$carb[!a]); n2 <- sum(!a)
      if (n1 < MIN_SIDE || n2 < MIN_SIDE) return(1)
      fisher.test(matrix(c(x2, n2 - x2, x1, n1 - x1), 2))$p.value
    }))
  }
  obs <- minp_fun(df[[yvar]])
  perm <- replicate(B_PERM, {
    y <- df[[yvar]]
    for (ix in idx) if (length(ix) > 1) y[ix] <- y[sample(ix)]
    minp_fun(y)
  })
  tibble(
    year_variable = yvar,
    best_p_observed = obs,
    permutation_p = (1 + sum(perm <= obs)) / (B_PERM + 1)
  )
}

set.seed(20260707)
perm_out <- bind_rows(
  if (nrow(scan_coll) > 0) perm_test(d, "collection_year", scan_coll$cut_from),
  if (nrow(scan_crea) > 0) perm_test(d, "creation_year", scan_crea$cut_from)
)
if (nrow(perm_out) > 0) {
  write_csv(perm_out, file.path(PATH_OUTPUTS, "Table_carbapenemase_cutpoint_permutation.csv"))
}

byproj <- d |>
  group_by(bioproject, submitter) |>
  summarise(
    isolates = n(),
    carb_positive = sum(carb),
    countries = paste(sort(unique(iso3)), collapse = ";"),
    collection_years = paste(range(collection_year, na.rm = TRUE), collapse = "-"),
    creation_years = paste(range(creation_year, na.rm = TRUE), collapse = "-"),
    .groups = "drop"
  ) |>
  arrange(desc(carb_positive), desc(isolates))
write_csv(byproj, file.path(PATH_OUTPUTS, "Table_carbapenemase_by_project.csv"))

fit_one <- function(df, outcome, terms, label) {
  dm <- df |>
    filter(!is.na(year_c)) |>
    mutate(y = as.integer(.data[[outcome]])) |>
    filter(!is.na(y)) |>
    droplevels()
  if (sum(dm$y) < 3) {
    return(tibble(outcome = outcome, model = label, term = NA_character_,
                  events = sum(dm$y), note = "fewer than 3 events"))
  }
  f <- as.formula(paste("y ~", paste(terms, collapse = " + ")))
  fit <- tryCatch(
    logistf(f, data = dm, control = logistf.control(maxit = 500),
            plcontrol = logistpl.control(maxit = 500)),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(tibble(outcome = outcome, model = label, term = NA_character_,
                  events = sum(dm$y), note = "fit failed"))
  }
  tibble(
    outcome = outcome, model = label, term = names(fit$coefficients),
    OR = exp(fit$coefficients), ci_lo = exp(fit$ci.lower), ci_hi = exp(fit$ci.upper),
    p = fit$prob, n = nrow(dm), events = sum(dm$y), note = NA_character_
  )
}

model_sets <- list(
  M0_year        = "year_c",
  M1_plus_taxon  = c("year_c", "taxon4"),
  M2_plus_china  = c("year_c", "taxon4", "china"),
  M3_plus_shrimp = c("year_c", "taxon4", "china", "shrimp")
)

mods <- bind_rows(lapply(c("carb", "ceph", "quin_i"), function(o) {
  bind_rows(lapply(names(model_sets), function(m) fit_one(d, o, model_sets[[m]], m)))
}))
write_csv(mods, file.path(PATH_OUTPUTS, "Table_temporal_models_collection_year.csv"))

loo <- function(var, groups) {
  bind_rows(lapply(groups, function(g) {
    r <- fit_one(
      d |> filter(.data[[var]] != g | is.na(.data[[var]])),
      "carb", model_sets$M1_plus_taxon, paste0("without ", g)
    )
    r |> filter(is.na(term) | term == "year_c")
  }))
}

top_proj <- byproj |> filter(carb_positive > 0, !is.na(bioproject)) |> slice_head(n = 3) |> pull(bioproject)
pos_countries <- d |> filter(carb) |> count(iso3, sort = TRUE) |> pull(iso3)
loo_out <- bind_rows(
  loo("bioproject", top_proj) |> mutate(scope = "project"),
  loo("iso3", pos_countries) |> mutate(scope = "country")
)
write_csv(loo_out, file.path(PATH_OUTPUTS, "Table_carbapenemase_loo.csv"))

reps <- map_dfr(seq_len(R_REP), function(r) {
  rep_d <- d |> group_by(cluster_key) |> slice_sample(n = 1) |> ungroup()
  fit_one(rep_d, "carb", model_sets$M3_plus_shrimp, "rep") |>
    filter(term == "year_c") |>
    mutate(draw = r, n_rep = n[1])
})
rep_sum <- tibble(
  draws = nrow(reps),
  isolates_per_draw = median(reps$n),
  events_median = median(reps$events),
  OR_median = median(reps$OR),
  OR_p2.5 = quantile(reps$OR, 0.025),
  OR_p97.5 = quantile(reps$OR, 0.975),
  p_median = median(reps$p),
  share_p_below_0.05 = mean(reps$p < 0.05)
)
write_csv(rep_sum, file.path(PATH_OUTPUTS, "Table_carbapenemase_cluster_resampling.csv"))

dh <- d |> filter(!is.na(year_c)) |> mutate(y = as.integer(carb))
hm <- tryCatch(
  glmmTMB(y ~ year_c + taxon4 + shrimp + (1 | iso3) + (1 | cluster_key),
          family = binomial, data = dh),
  error = function(e) NULL
)
if (!is.null(hm)) {
  hm_coef <- as_tibble(summary(hm)$coefficients$cond, rownames = "term")
  write_csv(hm_coef, file.path(PATH_OUTPUTS, "Table_carbapenemase_glmm_fixed.csv"))
}

strata <- function(var, label) {
  d |>
    filter(!is.na(.data[[var]])) |>
    group_by(level = as.character(.data[[var]])) |>
    summarise(n = n(), carb_x = sum(carb), ceph_x = sum(ceph), .groups = "drop") |>
    mutate(stratum = label)
}

st <- bind_rows(
  strata("iso3", "country"),
  strata("source_genus_query", "genus"),
  strata("organism_group", "species")
) |>
  mutate(
    carb_pct = round(100 * carb_x / n, 2),
    carb_lo  = round(100 * map2_dbl(carb_x, n, ~ wilson(.x, .y)[1]), 2),
    carb_hi  = round(100 * map2_dbl(carb_x, n, ~ wilson(.x, .y)[2]), 2),
    ceph_pct = round(100 * ceph_x / n, 2),
    ceph_lo  = round(100 * map2_dbl(ceph_x, n, ~ wilson(.x, .y)[1]), 2),
    ceph_hi  = round(100 * map2_dbl(ceph_x, n, ~ wilson(.x, .y)[2]), 2)
  ) |>
  arrange(stratum, desc(n))
write_csv(st, file.path(PATH_OUTPUTS, "Table_determinant_prevalence_strata.csv"))