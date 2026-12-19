# 81_table2_determinants.R
# Table 2 summarizing WHO-priority AMR determinants, prevalence, gene families, and Firth temporal ORs.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(purrr)
  library(tidyr)
  library(logistf)
  library(survival)
  library(flextable)
  library(officer)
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

MIN_SIDE <- 100L

wilson <- function(x, n) {
  as.numeric(suppressWarnings(prop.test(x, n, correct = FALSE))$conf.int)
}

pct_ci <- function(x, n) {
  ci <- wilson(x, n)
  sprintf("%d/%d (%.1f; %.1f to %.1f)", x, n, 100 * x / n, 100 * ci[1], 100 * ci[2])
}

gene_family <- function(g) {
  f <- str_replace(g, "[-_.]\\d+[A-Za-z]*(\\.\\d+)?$", "")
  f <- str_replace(f, "^(qnr[A-Z]+)\\d+$", "\\1")
  str_replace(f, "(-cr)\\d+$", "\\1")
}

master_path <- file.path(PATH_DATA_PROCESSED, "analytic_isolates_master.csv")
if (!file.exists(master_path)) stop("Missing master isolate file: ", master_path)

m <- read_csv(master_path, col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(
    across(c(carb, ceph, quin, shrimp), as.logical),
    collection_year = as.integer(collection_year)
  )

top2 <- names(sort(table(m$species), decreasing = TRUE))[seq_len(min(2L, n_distinct(m$species)))]
m <- m |>
  mutate(
    taxon4   = case_when(
      species %in% top2 ~ species,
      genus == "Vibrio" ~ "Other Vibrio",
      TRUE ~ "Non-Vibrio genera"
    ),
    taxon4   = relevel(factor(taxon4), ref = top2[1]),
    china    = relevel(factor(if_else(iso3 == "CHN", "China", "Other")), ref = "Other"),
    shrimp_f = relevel(factor(if_else(shrimp, "shrimp", "other")), ref = "other"),
    year_c   = collection_year - mean(collection_year, na.rm = TRUE)
  )

dets <- tribble(
  ~col,   ~label,                                   ~who,                                                          ~calls,
  "carb", "Carbapenemase genes",                    "Carbapenems (human-only class)",                               "carb_calls",
  "ceph", "ESBL and plasmid AmpC genes",            "Third and fourth generation cephalosporins (highest priority)",  "ceph_calls",
  "quin", "Plasmid-mediated quinolone genes (qnr)", "Quinolones (highest priority)",                                "qnr_calls"
)

within_year <- function(d, col) {
  dm <- d |> filter(!is.na(year_c)) |> mutate(y = as.integer(.data[[col]]))
  keep <- dm |>
    group_by(submitter_norm) |>
    filter(n_distinct(y) > 1L, n_distinct(collection_year) > 1L) |>
    ungroup() |>
    mutate(sub_f = factor(submitter_norm))
  k <- n_distinct(keep$submitter_norm)
  if (k < 1L || sum(keep$y) < 3L) return("not estimable")
  f <- if (k == 1L) y ~ year_c else y ~ year_c + sub_f
  fit <- tryCatch(
    logistf(f, data = keep,
            control = logistf.control(maxit = 500),
            plcontrol = logistpl.control(maxit = 500)),
    error = function(e) NULL
  )
  if (is.null(fit)) return("not estimable")
  sprintf("%.2f (%.2f to %.2f); %d submitters",
          exp(fit$coefficients["year_c"]),
          exp(fit$ci.lower["year_c"]),
          exp(fit$ci.upper["year_c"]),
          k)
}

trend <- function(d, col) {
  dm <- d |> filter(!is.na(year_c)) |> mutate(y = as.integer(.data[[col]])) |> droplevels()
  fit <- logistf(y ~ year_c + taxon4 + china + shrimp_f, data = dm,
                 control = logistf.control(maxit = 500),
                 plcontrol = logistpl.control(maxit = 500))
  sprintf("%.2f (%.2f to %.2f)",
          exp(fit$coefficients["year_c"]),
          exp(fit$ci.lower["year_c"]),
          exp(fit$ci.upper["year_c"]))
}

top_families <- function(d, calls_col, k = 3L) {
  v <- d[[calls_col]]
  v <- v[!is.na(v) & v != ""]
  if (length(v) == 0L) return("none")
  fam <- map(v, function(s) {
    unique(gene_family(str_replace(str_trim(str_split(s, ";")[[1]]), "=.*$", "")))
  })
  tb <- sort(table(unlist(fam)), decreasing = TRUE)
  n_show <- min(k, length(tb))
  paste0(names(tb)[seq_len(n_show)], " (", tb[seq_len(n_show)], ")", collapse = ", ")
}

tab <- bind_rows(lapply(seq_len(nrow(dets)), function(i) {
  col <- dets$col[i]
  d <- m |> filter(!is.na(.data[[col]]))
  tibble(
    Determinant                                  = dets$label[i],
    `WHO category`                               = dets$who[i],
    `Isolates, n/N (%; 95% CI)`                = pct_ci(sum(d[[col]]), nrow(d)),
    `Main gene families (isolates)`              = top_families(m, dets$calls[i]),
    `Adjusted OR per collection year (95% CI)`   = trend(m, col),
    `Within-submitter OR per year (95% CI)`      = within_year(m, col)
  )
}))

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)
write_csv(tab, file.path(PATH_OUTPUTS, "Table2_determinants.csv"))

ft <- flextable(tab) |>
  set_caption("Table 2. Determinants for antimicrobial classes of public health importance, and change by collection year") |>
  theme_booktabs() |>
  fontsize(size = 8, part = "all") |>
  autofit() |>
  fit_to_width(9.2) |>
  add_footer_lines(c(
    "Genotype calls only. Odds ratios (OR) are per year of BioSample collection date, from Firth logistic models adjusted for taxon, China and shrimp source.",
    "The within-submitter OR is from Firth logistic regression with a fixed effect for each submitter, using only submitters whose isolates differ in both outcome and collection year, so it removes differences between laboratories.",
    "WHO categories follow the WHO Medically Important Antimicrobials List (2024). CI, confidence interval."
  )) |>
  fontsize(size = 7.5, part = "footer")

out_dir <- file.path(PROJECT_ROOT, "Manuscript", "For Submission")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
f_out <- file.path(out_dir, "Table2.docx")
if (file.exists(f_out)) {
  file.copy(f_out, sub("\\.docx$", "_prev.docx", f_out), overwrite = TRUE)
}
doc <- read_docx() |> body_add_flextable(ft) |> body_end_section_landscape()
print(doc, target = f_out)