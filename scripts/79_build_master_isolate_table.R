# 79_build_master_isolate_table.R
# Purpose: Build the master analytic isolate table, public repository isolate list, and data retrieval log.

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

PAT_CARB     <- "bla(NDM(-\\d+)?|VIM(-\\d+)?|IMP(-\\d+)?|KPC(-\\d+)?|OXA-48|OXA-181|OXA-232|OXA-204|OXA-244|OXA-162)(=|\\b)"
PAT_CEPH     <- "bla(CTX-M(-\\d+)?|VEB(-\\d+)?|PER(-\\d+)?|GES(-\\d+)?|CMY(-\\d+)?|DHA(-\\d+)?|FOX(-\\d+)?|ACT(-\\d+)?|MIR(-\\d+)?)(=|\\b)"
PAT_QNR      <- "^qnr"
CONFIDENT_RE <- "=(COMPLETE|POINT)$"

pick <- function(nms, pattern) {
  hit <- nms[str_detect(nms, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) NA_character_ else hit[1]
}

iso_path   <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
flags_path <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_resistance_definitions.csv")
meta_path  <- file.path(PATH_DATA_RAW, "ncbi_biosample_analytic_isolates.csv")
if (!file.exists(iso_path))   stop("Missing analytic isolate file: ", iso_path)
if (!file.exists(flags_path)) stop("Missing resistance definitions file: ", flags_path)
if (!file.exists(meta_path))  stop("Missing BioSample metadata file: ", meta_path)

iso <- read_csv(iso_path, col_types = cols(.default = "c"), show_col_types = FALSE)
fl  <- read_csv(flags_path, col_types = cols(.default = "c"), show_col_types = FALSE) |>
  select(BioSample, starts_with("nc_")) |>
  mutate(across(starts_with("nc_"), as.logical))

meta <- read_csv(meta_path, col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(collection_year = suppressWarnings(as.integer(str_extract(collection_date, "^\\d{4}")))) |>
  select(biosample_accession, collection_date, collection_year, host, submitter, bioproject)

fs <- list.files(PATH_DATA_PROCESSED, pattern = "^ncbi_pathogendetection_.*_clean\\.csv$",
                 full.names = TRUE)
if (length(fs) == 0) stop("No clean genus files found in: ", PATH_DATA_PROCESSED)

lookup <- bind_rows(lapply(fs, function(f) {
  x <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE)
  nm <- names(x)
  tibble(
    biosample   = x[[pick(nm, "^biosample$")]],
    species     = x[[pick(nm, "organism")]],
    snp_cluster = x[[pick(nm, "^snp cluster$")]],
    assembly    = x[[pick(nm, "^assembly$")]],
    .groups     = NULL
  )
})) |>
  filter(biosample %in% iso$BioSample) |>
  distinct(biosample, .keep_all = TRUE)

toks <- map(iso$`AMR genotypes`, function(s) {
  if (is.na(s) || s == "") character(0) else str_trim(str_split(s, ",")[[1]])
})
calls <- function(pat) {
  map_chr(toks, function(t) paste(t[str_detect(t, pat)], collapse = "; "))
}

m <- iso |>
  left_join(meta, by = c("BioSample" = "biosample_accession")) |>
  left_join(lookup, by = c("BioSample" = "biosample")) |>
  left_join(fl, by = "BioSample") |>
  mutate(
    genus          = source_genus_query,
    creation_year  = as.integer(year),
    country        = countrycode(iso3, "iso3c", "country.name", warn = FALSE),
    isolation_source = `Isolation source`,
    submitter_norm = str_to_lower(str_squish(str_replace(coalesce(submitter, "unknown"), ",.*$", ""))),
    shrimp         = str_detect(coalesce(str_to_lower(isolation_source), ""), "shrimp|prawn"),
    any_call       = as.logical(any_resistance_gene),
    quin           = as.logical(has_quinolone_acquired),
    carb           = map_lgl(toks, ~ any(str_detect(.x, PAT_CARB))),
    carb_confident = map_lgl(toks, ~ any(str_detect(.x, PAT_CARB) & str_detect(.x, CONFIDENT_RE))),
    ceph           = map_lgl(toks, ~ any(str_detect(.x, PAT_CEPH))),
    carb_calls     = calls(PAT_CARB),
    ceph_calls     = calls(PAT_CEPH),
    qnr_calls      = calls(PAT_QNR),
    cluster_key    = if_else(is.na(snp_cluster) | snp_cluster == "", BioSample, snp_cluster)
  )

if (nrow(m) != 2361L || anyNA(m$species) || anyNA(m$nc_conf_90)) {
  stop("Master table validation failed (rows=", nrow(m),
       ", missing_species=", sum(is.na(m$species)),
       ", missing_nc_conf_90=", sum(is.na(m$nc_conf_90)), ").")
}

dir.create(PATH_OUTPUTS, recursive = TRUE, showWarnings = FALSE)

write_csv(
  m |> select(
    BioSample, assembly, genus, species, iso3, country, creation_year,
    collection_date, collection_year, isolation_source, host, submitter,
    submitter_norm, bioproject, snp_cluster, cluster_key, shrimp, any_call,
    nc_any_80, nc_any_90, nc_any_95, nc_conf_80, nc_conf_90, nc_conf_95,
    carb, carb_confident, ceph, quin, carb_calls, ceph_calls, qnr_calls,
    `AMR genotypes`
  ),
  file.path(PATH_DATA_PROCESSED, "analytic_isolates_master.csv")
)

write_csv(
  m |> select(
    BioSample, Assembly = assembly, Genus = genus, Species = species,
    Country = country, Collection_date = collection_date,
    Record_creation_year = creation_year, Isolation_source = isolation_source,
    Host = host, Submitter = submitter, BioProject = bioproject,
    SNP_cluster = snp_cluster, AMR_genotypes = `AMR genotypes`,
    Any_AMR_call = any_call, Nonconserved_determinant_confident = nc_conf_90,
    Carbapenemase_gene = carb, ESBL_AmpC_gene = ceph, qnr_gene = quin
  ),
  file.path(PATH_OUTPUTS, "Repository_isolate_list.csv")
)

raw_tsv <- list.files(PATH_DATA_RAW, pattern = "^ncbi_pathogendetection_.*_raw\\.tsv$",
                      full.names = TRUE)
batch_dir <- file.path(PATH_DATA_RAW, "biosample_analytic_batches")
batch_files <- if (dir.exists(batch_dir)) {
  list.files(batch_dir, pattern = "^batch_\\d+\\.csv$", full.names = TRUE)
} else {
  character(0)
}

log_tsv <- if (length(raw_tsv) > 0) {
  info_tsv <- file.info(raw_tsv)
  tibble(
    file     = basename(raw_tsv),
    modified = info_tsv$mtime,
    size_mb  = round(info_tsv$size / 1024^2, 2),
    source   = "NCBI Pathogen Detection isolates browser export"
  )
} else {
  tibble()
}

log_batches <- if (length(batch_files) > 0) {
  info_b <- file.info(batch_files)
  tibble(
    file     = sprintf("biosample batches (%d files)", length(batch_files)),
    modified = max(info_b$mtime),
    size_mb  = round(sum(info_b$size) / 1024^2, 2),
    source   = "NCBI BioSample E-utilities (last batch date)"
  )
} else {
  tibble()
}

log_sum <- bind_rows(log_tsv, log_batches)
write_csv(log_sum, file.path(PATH_OUTPUTS, "Repository_data_retrieval_log.csv"))