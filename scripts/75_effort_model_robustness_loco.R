# 75b_effort_loco_fast_checkpointed.R
#  Run cluster robust GLM and checkpointed parallel exchangeable GEE leave one country out checks plus separation and Cook's distance diagnostics.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(purrr)
  library(countrycode)
  library(geepack)
  library(sandwich)
  library(lmtest)
  library(parallel)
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

N_CORES               <- 4L
GEE_MAX_MINUTES       <- 60
HUMAN_DOMINATED_GENUS <- "Streptococcus"
HUMAN_ENTERIC_GROUP   <- "Vibrio cholerae"

OUTCOMES <- c(
  orig_acquired = "any_resistance_gene_acquired",
  nc_any_90     = "nc_any_90",
  nc_conf_90    = "nc_conf_90"
)

GLM_PAIRS <- list(
  c("nc_conf_90", "lg_all"),
  c("nc_conf_90", "lg_d2_clean"),
  c("nc_conf_90", "lg_all_clean"),
  c("nc_any_90", "lg_all"),
  c("orig_acquired", "lg_all")
)
GEE_PAIR <- c("nc_conf_90", "lg_d2_clean")

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)
dir_ck <- file.path(PATH_OUTPUTS, "checkpoints_loco")
dir.create(dir_ck, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(PATH_OUTPUTS, "loco_progress.log")

logmsg <- function(...) {
  cat(format(Sys.time(), "%H:%M:%S"), ..., "\n", file = log_file, append = TRUE)
}

pick <- function(nms, pattern) {
  hit <- nms[str_detect(nms, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) NA_character_ else hit[1]
}

frame <- bind_rows(lapply(TARGET_GENERA, function(g) {
  f <- file.path(PATH_DATA_PROCESSED, paste0("ncbi_pathogendetection_", g, "_clean.csv"))
  if (!file.exists(f)) stop("Missing clean genus file: ", f)
  x <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(x)
  tibble(
    genus_file     = rep(g, nrow(x)),
    organism_group = x[[pick(nm, "organism")]],
    biosample      = x[[pick(nm, "^biosample$")]],
    location       = x[[pick(nm, "^location$")]],
    create_date    = x[[pick(nm, "^create date$")]],
    .groups        = NULL
  )
})) |>
  mutate(
    iso3 = countrycode(str_trim(str_split_fixed(location, ":", 2)[, 1]),
                       "country.name", "iso3c", warn = FALSE),
    year = as.integer(str_extract(create_date, "^\\d{4}"))
  ) |>
  filter(!is.na(iso3), !is.na(year), year >= STUDY_START_YEAR, year <= STUDY_END_YEAR)

iso_path <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
if (!file.exists(iso_path)) stop("Missing analytic isolate file: ", iso_path)
iso <- read_csv(iso_path, col_select = BioSample, col_types = cols(.default = "c"),
                show_col_types = FALSE)

frame <- frame |>
  mutate(
    is_aq = biosample %in% iso$BioSample,
    d2    = genus_file != HUMAN_DOMINATED_GENUS & organism_group != HUMAN_ENTERIC_GROUP
  )
if (sum(frame$is_aq) != nrow(iso)) {
  stop("Aquaculture flag mismatch: expected ", nrow(iso), ", got ", sum(frame$is_aq), ".")
}

cy <- frame |>
  group_by(iso3, year) |>
  summarise(
    effort_all = n(),
    effort_d2  = sum(d2),
    aq_all     = sum(is_aq),
    aq_d2      = sum(is_aq & d2),
    .groups    = "drop"
  ) |>
  mutate(
    lg_all       = log(effort_all + 1),
    lg_all_clean = log(pmax(effort_all - aq_all, 0) + 1),
    lg_d2_clean  = log(pmax(effort_d2 - aq_d2, 0) + 1)
  )

fl_path <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_resistance_definitions.csv")
if (!file.exists(fl_path)) stop("Missing resistance definitions file: ", fl_path)
fl <- read_csv(fl_path, col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(
    year = as.integer(year),
    across(c(any_resistance_gene, any_resistance_gene_acquired, starts_with("nc_")), as.logical)
  )

dat <- fl |>
  left_join(cy |> select(iso3, year, starts_with("lg_")), by = c("iso3", "year"))
if (anyNA(dat$lg_all)) stop("Missing effort values after joining resistance definitions.")

prep <- function(dd, outcome, effort) {
  dd |>
    mutate(
      y        = as.integer(.data[[OUTCOMES[[outcome]]]]),
      x        = .data[[effort]],
      iso3_num = as.integer(factor(iso3))
    ) |>
    arrange(iso3_num)
}

glm_cr <- function(dd) {
  gl <- suppressWarnings(glm(y ~ x, family = binomial, data = dd))
  cr <- suppressWarnings(coeftest(gl, vcov = vcovCL(gl, cluster = dd$iso3)))
  tibble(
    method   = "Cluster-robust GLM",
    estimate = cr["x", "Estimate"],
    se       = cr["x", "Std. Error"],
    p        = cr["x", "Pr(>|z|)"]
  )
}

gee_fit <- function(dd) {
  ge <- suppressWarnings(
    geeglm(y ~ x, id = iso3_num, data = dd, family = binomial, corstr = "exchangeable")
  )
  g <- summary(ge)$coefficients
  tibble(
    method   = "GEE exchangeable",
    estimate = g["x", "Estimate"],
    se       = g["x", "Std.err"],
    p        = g["x", "Pr(>|W|)"]
  )
}

# ---- 1. Cluster-robust GLM leave-one-country-out ----
glm_loco <- bind_rows(lapply(GLM_PAIRS, function(pr) {
  dd <- prep(dat, pr[1], pr[2])
  base <- glm_cr(dd)
  bind_rows(lapply(unique(dd$iso3), function(cn) {
    sub <- dd |> filter(iso3 != cn)
    glm_cr(sub) |> mutate(removed = cn, isolates_removed = sum(dd$iso3 == cn))
  })) |>
    mutate(outcome = pr[1], effort = pr[2], estimate_full = base$estimate, p_full = base$p)
}))

# ---- 2. Checkpointed parallel GEE leave-one-country-out ----
dd0 <- prep(dat, GEE_PAIR[1], GEE_PAIR[2])
tt <- system.time(base_gee <- gee_fit(dd0))["elapsed"]
countries <- unique(dd0$iso3)
projected <- tt * length(countries) / N_CORES / 60 * 0.8
if (projected > GEE_MAX_MINUTES) {
  stop("Projected GEE LOCO runtime (", round(projected, 1),
       " min) exceeds GEE_MAX_MINUTES (", GEE_MAX_MINUTES, ").")
}

logmsg("GEE LOCO start:", length(countries), "countries")

fit_country <- function(cn) {
  f_ck <- file.path(dir_ck, paste0("gee_", GEE_PAIR[1], "_", GEE_PAIR[2], "_", cn, ".rds"))
  if (file.exists(f_ck)) return(readRDS(f_ck))
  t0 <- Sys.time()
  sub <- dd0 |>
    filter(iso3 != cn) |>
    mutate(iso3_num = as.integer(factor(iso3))) |>
    arrange(iso3_num)
  r <- tryCatch(
    gee_fit(sub) |> mutate(removed = cn, isolates_removed = sum(dd0$iso3 == cn)),
    error = function(e) NULL
  )
  if (!is.null(r)) saveRDS(r, f_ck)
  logmsg("removed", cn, "| done in",
         round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s |",
         if (is.null(r)) "FAILED" else "ok")
  r
}

workers <- min(N_CORES, max(1L, parallel::detectCores(logical = TRUE)))
gee_list <- if (.Platform$OS.type == "unix" && workers > 1L) {
  mclapply(countries, fit_country, mc.cores = workers, mc.preschedule = FALSE)
} else {
  lapply(countries, fit_country)
}

gee_loco <- bind_rows(gee_list) |>
  mutate(
    outcome = GEE_PAIR[1],
    effort = GEE_PAIR[2],
    estimate_full = base_gee$estimate,
    p_full = base_gee$p
  )

loco_all <- bind_rows(glm_loco, gee_loco) |>
  mutate(change = estimate - estimate_full)
write_csv(loco_all, file.path(PATH_OUTPUTS, "Table_effort_loco.csv"))

loco_sum <- loco_all |>
  group_by(outcome, effort, method) |>
  summarise(
    full_estimate    = first(estimate_full),
    loco_min         = min(estimate),
    loco_max         = max(estimate),
    n_fits           = n(),
    n_p_below_0.05   = sum(p < 0.05, na.rm = TRUE),
    sign_flips       = sum(sign(estimate) != sign(estimate_full)),
    most_influential = removed[which.max(abs(change))],
    .groups          = "drop"
  )
write_csv(loco_sum, file.path(PATH_OUTPUTS, "Table_effort_loco_summary.csv"))

# ---- 3. Separation and Cook's distance diagnostics ----
sep <- dat |>
  group_by(iso3) |>
  summarise(isolates = n(), positives = sum(nc_conf_90), .groups = "drop") |>
  mutate(
    no_variation = positives == 0 | positives == isolates,
    country = countrycode(iso3, "iso3c", "country.name", warn = FALSE)
  )
write_csv(sep, file.path(PATH_OUTPUTS, "Table_effort_diagnostics_separation.csv"))

agg <- dat |>
  group_by(iso3, year, lg_all) |>
  summarise(n = n(), x = sum(nc_conf_90), .groups = "drop")
gl_agg <- suppressWarnings(glm(cbind(x, n - x) ~ lg_all, family = binomial, data = agg))
agg$cooks <- cooks.distance(gl_agg)
top_cook <- agg |>
  arrange(desc(cooks)) |>
  head(10) |>
  mutate(country = countrycode(iso3, "iso3c", "country.name", warn = FALSE))
write_csv(top_cook, file.path(PATH_OUTPUTS, "Table_effort_cooks_distance.csv"))

logmsg("Script 75b finished")