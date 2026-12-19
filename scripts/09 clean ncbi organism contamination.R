# 09_clean_ncbi_organism_contamination.R
# Purpose: the NCBI Isolates Browser free-text search pulls in unrelated organisms (confirmed: your Edwardsiella file is 537/886 rows of other genera — E. coli, Salmonella, etc. — because "isolation" as plain text matches broadly). This filters every ncbi_pathogendetection_*.tsv file down to rows whose "Organism group" column genuinely starts with the target genus, and reports exactly how much was dropped from each.

required_pkgs <- c("dplyr", "readr", "here", "stringr", "purrr")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(dplyr)
library(readr)
library(here)
library(stringr)
library(purrr)

candidate_paths <- c(
  file.path(dirname(here::here()), "Data", "00_config.R"),
  here::here("Data", "00_config.R"),
  here::here("00_config.R"),
  "00_config.R"
)
config_path <- candidate_paths[file.exists(candidate_paths)][1]
if (is.na(config_path)) stop("Cannot locate 00_config.R.")
source(config_path)

clean_one_genus <- function(genus) {
  raw_path <- file.path(PATH_DATA_RAW, paste0("ncbi_pathogendetection_", genus, "_raw.tsv"))
  if (!file.exists(raw_path)) {
    message(genus, ": file not found at ", raw_path, " — skipping.")
    return(NULL)
  }
  
  df <- read_tsv(raw_path, show_col_types = FALSE)
  # NCBI's export names the column "#Organism group" with a leading '#'
  org_col <- names(df)[str_detect(names(df), "Organism group")][1]
  
  n_before <- nrow(df)
  df_clean <- df %>% filter(str_starts(.data[[org_col]], genus))
  n_after <- nrow(df_clean)
  
  message(genus, ": kept ", n_after, " of ", n_before, " rows (",
          round(100 * n_after / n_before, 1), "%). Dropped organisms found: ",
          paste(setdiff(unique(df[[org_col]]), unique(df_clean[[org_col]])), collapse = "; "))
  
  out_path <- file.path(PATH_DATA_PROCESSED, paste0("ncbi_pathogendetection_", genus, "_clean.csv"))
  write_csv(df_clean, out_path)
  message("  Saved: ", out_path)
  
  tibble(genus = genus, n_before = n_before, n_after = n_after)
}

summary_all <- map_df(TARGET_GENERA, clean_one_genus)
print(summary_all)

write_csv(summary_all, file.path(PATH_DATA_PROCESSED, "ncbi_cleaning_summary.csv"))
message("\nSummary saved to Data/processed/ncbi_cleaning_summary.csv")