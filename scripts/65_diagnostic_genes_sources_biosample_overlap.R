# 65_diagnostic_genes_sources_biosample_overlap.R
# Purpose: Run read-only revision diagnostics covering Plesiomonas records, BioSample overlap, AMR gene prevalence, and excluded isolation sources.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(tidyr)
})

PATH_PROC <- "../Data/processed"
PATH_RAW  <- "../Data/raw"
PATH_OUT  <- "../Outputs"

if (!dir.exists(PATH_PROC)) stop("Missing processed directory: ", PATH_PROC)
if (!dir.exists(PATH_RAW))  stop("Missing raw directory: ", PATH_RAW)
dir.create(PATH_OUT, recursive = TRUE, showWarnings = FALSE)

pick <- function(nms, pattern) {
  hit <- nms[str_detect(nms, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) NA_character_ else hit[1]
}

BLANK_TOKENS <- c("na", "n/a", "missing", "not collected", "not provided",
                  "not applicable", "unknown", "restricted access", "none")

is_blank <- function(x) {
  x <- str_to_lower(str_trim(as.character(x)))
  is.na(x) | x == "" | x %in% BLANK_TOKENS
}

fs <- list.files(PATH_PROC, pattern = "^ncbi_pathogendetection_.*_clean\\.csv$", full.names = TRUE)
if (length(fs) == 0) stop("No clean genus files found in: ", PATH_PROC)

all_rows <- bind_rows(lapply(fs, function(f) {
  g <- str_match(basename(f), "^ncbi_pathogendetection_(.*)_clean\\.csv$")[, 2]
  d <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(d)
  tibble(
    genus_file       = rep(g, nrow(d)),
    organism_group   = d[[pick(nm, "organism")]],
    biosample        = d[[pick(nm, "^biosample$")]],
    isolation_source = d[[pick(nm, "^isolation source$")]],
    create_date      = d[[pick(nm, "^create date$")]],
    amr              = d[[pick(nm, "^amr genotypes$")]]
  )
})) |> mutate(row_id = row_number())

iso_path <- file.path(PATH_PROC, "ncbi_isolates_analytic_isolate_level.csv")
if (!file.exists(iso_path)) stop("Missing analytic isolate file: ", iso_path)
iso <- read_csv(iso_path, col_types = cols(.default = "c"), show_col_types = FALSE)
iso_bs <- iso$BioSample

all_rows <- all_rows |> mutate(in_analytic = biosample %in% iso_bs)

# ---- A. Plesiomonas raw file ----
f_pl <- file.path(PATH_RAW, "ncbi_pathogendetection_Plesiomonas_raw.tsv")
if (file.exists(f_pl)) {
  pl <- read_tsv(f_pl, col_types = cols(.default = "c"), show_col_types = FALSE)
  c_org <- pick(names(pl), "organism")
  if (!is.na(c_org)) {
    pc <- pl |> count(organism_group = .data[[c_org]], sort = TRUE)
    write_csv(pc, file.path(PATH_OUT, "Diag65_plesiomonas_raw_organism_groups.csv"))
  }
}

# ---- B. BioSample raw overlap ----
f_bs <- file.path(PATH_RAW, "ncbi_biosample_raw.csv")
if (file.exists(f_bs)) {
  bs <- read_csv(f_bs, col_types = cols(.default = "c"), show_col_types = FALSE) |>
    mutate(collection_year = suppressWarnings(as.integer(str_extract(collection_date, "^\\d{4}"))))
  ov <- bs |>
    inner_join(
      all_rows |> distinct(biosample, .keep_all = TRUE) |>
        select(biosample, genus_file, create_date, in_analytic),
      by = c("biosample_accession" = "biosample")
    )
  if (nrow(ov) > 0) {
    ov <- ov |>
      mutate(
        create_year = as.integer(str_sub(create_date, 1, 4)),
        year_diff = create_year - collection_year
      )
    ok <- ov |> filter(!is.na(year_diff))
    if (nrow(ok) > 0) print(summary(ok$year_diff))
  }
}

# ---- D to F. AMR genotype parsing and gene prevalence ----
long <- all_rows |>
  filter(!is_blank(amr)) |>
  transmute(
    row_id, genus_file, organism_group, in_analytic,
    token = str_split(amr, ",")
  ) |>
  unnest(token) |>
  mutate(
    token  = str_trim(token),
    gene   = str_replace(token, "=.*$", ""),
    status = if_else(str_detect(token, "="), str_replace(token, "^[^=]*=", ""), NA_character_)
  )

la <- long |> filter(in_analytic)
write_csv(
  la |> count(genus_file, status, gene, name = "n_calls"),
  file.path(PATH_OUT, "Diag65_analytic_gene_status_counts.csv")
)

grp_n <- all_rows |> count(genus_file, organism_group, name = "n_group")
cnt <- function(x, nm) {
  x |>
    distinct(row_id, genus_file, organism_group, gene) |>
    count(genus_file, organism_group, gene, name = nm)
}

gp <- cnt(long, "n_any") |>
  left_join(
    cnt(long |> filter(status == "COMPLETE"), "n_complete"),
    by = c("genus_file", "organism_group", "gene")
  ) |>
  mutate(n_complete = coalesce(n_complete, 0L)) |>
  left_join(grp_n, by = c("genus_file", "organism_group")) |>
  mutate(
    pct_any = round(100 * n_any / n_group, 1),
    pct_complete = round(100 * n_complete / n_group, 1)
  ) |>
  arrange(genus_file, organism_group, desc(pct_any))
write_csv(gp, file.path(PATH_OUT, "Diag65_gene_prevalence_by_organism_group.csv"))

# ---- G. Isolation-source strings among excluded records ----
ex <- all_rows |>
  filter(!in_analytic, !is_blank(isolation_source)) |>
  mutate(src = str_to_lower(str_trim(isolation_source))) |>
  count(genus_file, src, sort = TRUE, name = "n") |>
  group_by(genus_file) |>
  slice_head(n = 300) |>
  ungroup()
write_csv(ex, file.path(PATH_OUT, "Diag65_excluded_isolation_source_top300.csv"))