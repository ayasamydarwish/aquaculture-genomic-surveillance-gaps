# 66_biosample_retrieval_analytic_isolates.R
# Purpose: Retrieve and merge NCBI BioSample metadata for analytic isolates in resumable batches.

suppressPackageStartupMessages({
  library(rentrez)
  library(xml2)
  library(dplyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(tibble)
})

source("00_config.R")

if (exists("NCBI_API_KEY") && nchar(NCBI_API_KEY) > 0) set_entrez_key(NCBI_API_KEY)
if (!exists("NCBI_EMAIL") || nchar(NCBI_EMAIL) == 0) {
  message("NCBI_EMAIL is not set in .Renviron.")
}

BATCH_SIZE  <- 50L
MAX_TRIES   <- 4L
dir_batches <- file.path(PATH_DATA_RAW, "biosample_analytic_batches")
dir.create(dir_batches, showWarnings = FALSE, recursive = TRUE)

iso_path <- file.path(PATH_DATA_PROCESSED, "ncbi_isolates_analytic_isolate_level.csv")
if (!file.exists(iso_path)) stop("Missing analytic isolate file: ", iso_path)

iso <- read_csv(iso_path, col_select = BioSample, col_types = cols(.default = "c"),
                show_col_types = FALSE)
acc_all <- unique(iso$BioSample[!is.na(iso$BioSample)])
batches <- split(acc_all, ceiling(seq_along(acc_all) / BATCH_SIZE))

parse_biosample_xml <- function(xml_string) {
  doc <- read_xml(xml_string)
  samples <- xml_find_all(doc, ".//BioSample")
  map_dfr(samples, function(s) {
    get_attr <- function(nm) {
      node <- xml_find_first(
        s, sprintf('.//Attribute[@harmonized_name="%s" or @attribute_name="%s"]', nm, nm)
      )
      if (length(node) == 0 || inherits(node, "xml_missing")) NA_character_ else xml_text(node)
    }
    proj <- xml_attr(xml_find_all(s, './/Links/Link[@target="bioproject"]'), "label")
    tibble(
      biosample_accession = xml_attr(s, "accession"),
      organism            = xml_text(xml_find_first(s, ".//Organism/OrganismName")),
      collection_date     = get_attr("collection_date"),
      geo_loc_name        = get_attr("geo_loc_name"),
      isolation_source    = get_attr("isolation_source"),
      host                = get_attr("host"),
      strain              = get_attr("strain"),
      lat_lon             = get_attr("lat_lon"),
      submitter           = xml_text(xml_find_first(s, ".//Owner/Name")),
      bioproject          = paste(unique(proj[!is.na(proj)]), collapse = ";"),
      submission_date     = xml_attr(s, "submission_date"),
      publication_date    = xml_attr(s, "publication_date")
    )
  })
}

FIELD_TAG <- "[Accession]"
fetch_batch <- function(accs) {
  term <- paste0(accs, FIELD_TAG, collapse = " OR ")
  s <- entrez_search(db = "biosample", term = term, retmax = length(accs) + 5L,
                     use_history = TRUE)
  if (s$count == 0) return(NULL)
  x <- entrez_fetch(db = "biosample", web_history = s$web_history,
                    rettype = "full", retmode = "xml", retmax = length(accs) + 5L)
  parse_biosample_xml(x)
}

fetch_with_retry <- function(accs) {
  for (k in seq_len(MAX_TRIES)) {
    res <- tryCatch(
      fetch_batch(accs),
      error = function(e) {
        message("Batch attempt ", k, " failed: ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(res) && nrow(res) > 0) return(res)
    Sys.sleep(5 * k)
  }
  NULL
}

if (length(batches) > 0 && !file.exists(file.path(dir_batches, "batch_0001.csv"))) {
  test <- tryCatch(
    entrez_search(db = "biosample",
                  term = paste0(batches[[1]], FIELD_TAG, collapse = " OR "),
                  retmax = 1L),
    error = function(e) NULL
  )
  if (is.null(test) || test$count == 0) {
    FIELD_TAG <- "[ACCN]"
    test2 <- tryCatch(
      entrez_search(db = "biosample",
                    term = paste0(batches[[1]], FIELD_TAG, collapse = " OR "),
                    retmax = 1L),
      error = function(e) NULL
    )
    if (is.null(test2) || test2$count == 0) {
      stop("Neither [Accession] nor [ACCN] returned records for batch 1.")
    }
  }
}

for (i in seq_along(batches)) {
  f_out <- file.path(dir_batches, sprintf("batch_%04d.csv", i))
  if (file.exists(f_out)) next
  res <- fetch_with_retry(batches[[i]])
  if (!is.null(res)) {
    write_csv(res, f_out)
  } else {
    warning("Batch ", i, " failed after ", MAX_TRIES, " attempts.")
  }
  sleep_sec <- if (exists("NCBI_API_KEY") && nchar(NCBI_API_KEY) > 0) 0.15 else 0.45
  Sys.sleep(sleep_sec)
}

bf <- list.files(dir_batches, pattern = "^batch_\\d+\\.csv$", full.names = TRUE)
if (length(bf) == 0) stop("No BioSample batch files were retrieved.")

bs <- bind_rows(lapply(bf, read_csv, col_types = cols(.default = "c"), show_col_types = FALSE)) |>
  distinct(biosample_accession, .keep_all = TRUE)

missing <- setdiff(acc_all, bs$biosample_accession)
if (length(missing) > 0) {
  write_csv(
    tibble(biosample_accession = missing),
    file.path(PATH_DATA_RAW, "biosample_analytic_missing_accessions.csv")
  )
}

write_csv(bs, file.path(PATH_DATA_RAW, "ncbi_biosample_analytic_isolates.csv"))