# 90_export_keyword_lists.R
# Purpose: Export keyword filter reference list and verify term consistency across config and analysis scripts.
# Input: 00_config.R, 10 clean ncbi isolates panel.R, 69_validation_sample_design.R, 78_sector_gap_numerator_variants.R
options(stringsAsFactors = FALSE)
.this_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NA_character_)
SCRIPTS_DIR  <- if (!is.na(.this_dir) && dir.exists(file.path(.this_dir, "..", "Data"))) normalizePath(.this_dir) else normalizePath(getwd(), mustWork = TRUE)
PROJECT_ROOT <- normalizePath(file.path(SCRIPTS_DIR, ".."), mustWork = TRUE)
REF_DIR <- file.path(PROJECT_ROOT, "Data", "reference")
OUT_DIR <- file.path(PROJECT_ROOT, "Outputs")
dir.create(REF_DIR, showWarnings = FALSE, recursive = TRUE)

CONFIG_FILE   <- file.path(SCRIPTS_DIR, "00_config.R")
SCRIPT_FILES  <- c("10 clean ncbi isolates panel.R", "69_validation_sample_design.R", "78_sector_gap_numerator_variants.R")
CONFIG_VAR    <- "AQUACULTURE_KEYWORDS"
CANDIDATE_VARS <- c("SCRIPT10_EXTRA_TERMS", "FISH_SPECIFIC_TERMS", "STRICT_TERMS")

find_assign <- function(expr, name) {
  out <- list()
  walk <- function(e) {
    if (is.call(e)) {
      if (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) {
        lhs <- e[[2]]
        if (is.name(lhs) && identical(as.character(lhs), name)) out[[length(out) + 1]] <<- e[[3]]
      }
      for (k in seq_along(e)) tryCatch(walk(e[[k]]), error = function(err) NULL)
    }
  }
  walk(expr)
  out
}

cfg_env <- new.env()
cfg_exprs <- parse(CONFIG_FILE, keep.source = FALSE)
cfg_hits <- unlist(lapply(cfg_exprs, find_assign, name = CONFIG_VAR), recursive = FALSE)
if (length(cfg_hits) != 1) stop("Expected exactly one assignment of ", CONFIG_VAR, " in 00_config.R, found ", length(cfg_hits))
config_terms <- eval(cfg_hits[[1]], cfg_env)
assign(CONFIG_VAR, config_terms, envir = cfg_env)
cat("00_config.R", CONFIG_VAR, ":", length(config_terms), "terms\n")

res <- list(); ref_terms <- NULL
for (sf in SCRIPT_FILES) {
  p <- file.path(SCRIPTS_DIR, sf)
  if (!file.exists(p)) { cat("NOT FOUND:", sf, "\n"); next }
  ex <- parse(p, keep.source = FALSE)
  env <- new.env(parent = cfg_env)
  found <- NULL
  for (v in CANDIDATE_VARS) {
    hits <- unlist(lapply(ex, find_assign, name = v), recursive = FALSE)
    for (h in hits) {
      val <- tryCatch(eval(h, env), error = function(e) NULL)
      if (is.character(val)) { assign(v, val, envir = env); found <- list(var = v, terms = val) }
    }
  }
  txt <- readLines(p, warn = FALSE, encoding = "UTF-8")
  ic <- sum(grepl("ignore_case|ignore\\.case", txt))
  if (is.null(found)) { cat(sf, ": no term vector found\n"); next }
  res[[sf]] <- data.frame(script = sf, variable = found$var,
                          n_terms_case_sensitive = length(unique(found$terms)),
                          n_terms_case_insensitive = length(unique(tolower(found$terms))),
                          lines_with_ignore_case = ic,
                          stringsAsFactors = FALSE)
  res[[sf]]$terms <- list(found$terms)
  if (is.null(ref_terms)) ref_terms <- found$terms
}
if (is.null(ref_terms)) stop("No term vector could be read from the scripts.")

summ <- do.call(rbind, lapply(res, function(d) {
  t <- d$terms[[1]]
  d$same_set_as_first_script_ignoring_case <- setequal(unique(tolower(t)), unique(tolower(ref_terms)))
  d$terms <- NULL; d }))
print(summ, row.names = FALSE)
write.csv(summ, file.path(OUT_DIR, "Table_keyword_list_consistency.csv"), row.names = FALSE)

extra <- setdiff(unique(tolower(ref_terms)), tolower(config_terms))
all_terms <- unique(c(config_terms, ref_terms))
all_terms <- all_terms[!duplicated(tolower(all_terms))]
ref <- data.frame(term = all_terms,
                  in_00_config = tolower(all_terms) %in% tolower(config_terms),
                  added_in_analysis_scripts = tolower(all_terms) %in% extra,
                  stringsAsFactors = FALSE)
write.csv(ref, file.path(REF_DIR, "keywords_filter_terms.csv"), row.names = FALSE)
cat("\nDistinct terms ignoring case:", nrow(ref), "| of which from 00_config.R:", sum(ref$in_00_config),
    "| added in scripts:", sum(ref$added_in_analysis_scripts), "\n")
cat("Distinct terms treating upper and lower case as different:", length(unique(ref_terms)), "\n")
cat("Written:", file.path(REF_DIR, "keywords_filter_terms.csv"), "\n")
cat("Written:", file.path(OUT_DIR, "Table_keyword_list_consistency.csv"), "\n")