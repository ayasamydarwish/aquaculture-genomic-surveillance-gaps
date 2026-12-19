# 80_table1_study_population.R
# Table 1 summarizing the analytic isolate population and AMR determinant carriage with Wilson 95% CIs.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(purrr)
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

MIN_SPECIES_N <- 50L

wilson <- function(x, n) {
  as.numeric(suppressWarnings(prop.test(x, n, correct = FALSE))$conf.int)
}

fmt_ci <- function(x, n) {
  ci <- wilson(x, n)
  sprintf("%.1f (%.1f to %.1f)", 100 * x / n, 100 * ci[1], 100 * ci[2])
}

fmt_iqr <- function(y) {
  y <- y[!is.na(y)]
  q <- quantile(y, c(0.25, 0.5, 0.75))
  sprintf("%d (%d to %d)", round(q[2]), round(q[1]), round(q[3]))
}

master_path <- file.path(PATH_DATA_PROCESSED, "analytic_isolates_master.csv")
if (!file.exists(master_path)) stop("Missing master isolate file: ", master_path)

m <- read_csv(master_path, col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(
    across(c(any_call, nc_conf_90), as.logical),
    collection_year = as.integer(collection_year)
  )

if (nrow(m) != 2361L) {
  stop("Expected 2361 analytic isolates, found ", nrow(m), ".")
}

row_fun <- function(d, label, type) {
  tibble(
    Group                                 = label,
    row_type                              = type,
    Isolates                              = nrow(d),
    Countries                             = n_distinct(d$iso3),
    `Collection year, median (IQR)`       = fmt_iqr(d$collection_year),
    `Any AMR gene call, % (95% CI)`       = fmt_ci(sum(d$any_call), nrow(d)),
    `Non-conserved determinant, % (95% CI)` = fmt_ci(sum(d$nc_conf_90), nrow(d))
  )
}

genera <- m |> count(genus, sort = TRUE) |> pull(genus)

rows <- bind_rows(lapply(genera, function(g) {
  dg <- m |> filter(genus == g)
  sp <- dg |> count(species, sort = TRUE) |> filter(n >= MIN_SPECIES_N) |> pull(species)
  other_dg <- dg |> filter(!species %in% sp)
  bind_rows(
    row_fun(dg, g, "genus"),
    bind_rows(lapply(sp, function(s) row_fun(dg |> filter(species == s), s, "species"))),
    if (nrow(other_dg) > 0) row_fun(other_dg, "Other species", "other")
  )
})) |>
  bind_rows(row_fun(m, "All isolates", "total"))

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)
write_csv(rows, file.path(PATH_OUTPUTS, "Table1_study_population.csv"))

ft <- flextable(rows |> select(-row_type)) |>
  set_caption("Table 1. Fish- and shrimp-associated isolates in the analytic set, with carriage of resistance determinants") |>
  theme_booktabs() |>
  fontsize(size = 9, part = "all") |>
  bold(i = which(rows$row_type %in% c("genus", "total")), bold = TRUE) |>
  italic(i = which(rows$row_type %in% c("genus", "species")), j = 1, italic = TRUE) |>
  padding(i = which(rows$row_type %in% c("species", "other")), j = 1, padding.left = 14) |>
  align(j = 2:(ncol(rows) - 1L), align = "center", part = "all") |>
  autofit() |>
  fit_to_width(6.3) |>
  add_footer_lines(c(
    "Genotype calls only. Phenotypic resistance was not assessed.",
    "Any AMR gene call: at least one gene or mutation call by AMRFinderPlus, any call status.",
    "Non-conserved determinant: at least one COMPLETE or POINT call for a gene family found in fewer than 90% of isolates of the same species in the full NCBI Pathogen Detection data.",
    "Collection year from BioSample (missing for some isolates). IQR, interquartile range. CI, Wilson 95% confidence interval."
  )) |>
  fontsize(size = 8, part = "footer")

out_dir <- file.path(PROJECT_ROOT, "Manuscript", "For Submission")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
f_out <- file.path(out_dir, "Table1.docx")
if (file.exists(f_out)) {
  file.copy(f_out, sub("\\.docx$", "_prev.docx", f_out), overwrite = TRUE)
}
print(read_docx() |> body_add_flextable(ft), target = f_out)