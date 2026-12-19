# Code and data for: Global Gaps in Public Genomic Surveillance of Fish and Shrimp Associated Bacteria

Companion repository for the manuscript **Global Gaps in Public Genomic Surveillance of Fish and Shrimp Associated Bacteria: Resistance Determinants and Carbapenemase Gene Detection** (Letters in Applied Microbiology, manuscript LAMICRO-2026-0597).

Scripts, accession lists, keyword lists, validation labels, gene classification rules and result tables for a study of public NCBI Pathogen Detection genomes of Aeromonas, Edwardsiella, Streptococcus and Vibrio from fish and shrimp associated sources.

Archived version: DOI to be added after the first release.

## What is in this repository

| Type of file | Number of files |
|---|---|
| accession |  2 |
| diagnostic |  4 |
| docx_table |  2 |
| figure |  8 |
| processed | 60 |
| raw_snapshot |  5 |
| reference |  3 |
| script | 32 |
| table | 46 |
| validation |  9 |

Top-level folders: `Data/`, `Outputs/`, `scripts/`. The folder layout mirrors the analysis project, which the scripts expect (working directory = the scripts folder).

Every file that is listed in `FILE_INVENTORY.csv` has its size, checksum, role and the manuscript item it supports. `DATA_DICTIONARY.csv` lists the columns of each table. `SCRIPTS_INDEX.md` repeats the header of each script.

## Data snapshot

NCBI Pathogen Detection is a live database, so the exact exports used here (13 July 2026) are stored in `Data/raw/`. Do not re-download the database and expect identical counts. The cleaned genus files are not stored. Script `09 clean ncbi organism contamination.R` creates them in `Data/processed/` from the raw exports.

## Data retrieval dates

| file | modified | size_mb | source |
|---|---|---|---|
| ncbi_pathogendetection_Aeromonas_raw.tsv | 2026-07-12T22:23:44Z |  0.98 | NCBI Pathogen Detection isolates browser export |
| ncbi_pathogendetection_Edwardsiella_raw.tsv | 2026-07-12T22:29:40Z |  0.30 | NCBI Pathogen Detection isolates browser export |
| ncbi_pathogendetection_Plesiomonas_raw.tsv | 2026-07-12T22:31:21Z |  0.22 | NCBI Pathogen Detection isolates browser export |
| ncbi_pathogendetection_Streptococcus_raw.tsv | 2026-07-12T22:30:55Z | 48.10 | NCBI Pathogen Detection isolates browser export |
| ncbi_pathogendetection_Vibrio_raw.tsv | 2026-07-12T22:27:57Z | 11.01 | NCBI Pathogen Detection isolates browser export |
| biosample batches (48 files) | 2026-12-08T21:31:25Z |  0.47 | NCBI BioSample E-utilities (last batch date) |

Times in the table are UTC. The Pathogen Detection exports were made on 13 July 2026 in Egypt (UTC+3), which is 12 July, 22:23 to 22:31 UTC. BioSample records were retrieved on 8 December 2026.

FAO FishStat production data come from the R package fishstat, version 2026.1.0.0.

## How to run

1. Install R (4.6.1 was used) and the packages in `software_versions.csv`.
2. Open `scripts/Global_Genomics.Rproj` in RStudio so that the working directory is the scripts folder.
3. The data snapshot is already in `Data/raw/`.
4. Run `09 clean ncbi organism contamination.R` first, then the other scripts in numeric order of their file names (see `SCRIPTS_INDEX.md`). The random seed is set in `00_config.R`.

Script numbers 71, 72 and 76 are intentionally unused. Scripts 80 to 87 also write a copy of their tables and figures to `Manuscript/For Submission/`. Create that folder if it is missing. Scripts 01, 66 and 73 query NCBI online. Their outputs are already stored in `Data/raw/` and `Outputs/`, so skip them when reproducing the results. Running them again retrieves current records and changes the counts. Script 01 and scripts 57 to 59 belong to the first version of the analysis. They are kept because script 65 reads the file made by script 01 and the Results quote numbers from scripts 57 to 59.

Scripts for analyses that were removed from the manuscript during revision (governance indicators, antibiotic imports, climate data and the first-version figures) are not included.

## Isolate accessions and validation files

`Outputs/Repository_isolate_list.csv` lists the 2,361 flagged isolates with BioSample and assembly accessions. Validation sheets, labels and adjudication rules are in `Outputs/Validation_*` and `Data/reference/`. The 41 candidate keyword terms are in `Data/reference/validation_candidate_vocabulary.csv`. The 18 filter terms are in `Data/reference/keywords_filter_terms.csv`. The gene classification rules are in `Outputs/Table_gene_classification_by_species.csv` and `Outputs/Table_gene_conservation_by_species.csv`, and are printed in the Supplementary Materials.

## Licence and citation

Code: MIT (`LICENSE`). Data tables and documentation: CC-BY-4.0 (`LICENSE-DATA`). Cite using `CITATION.cff`.

Contact: mustafa.shref@fvtm.bu.edu.eg
