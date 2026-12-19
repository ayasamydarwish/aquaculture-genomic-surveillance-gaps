# 86_supplementary_tables.R
# Supplementary Tables S1 to S3.
# Input: Table_validation_*.csv, Table_prevalence_by_definition.csv, Table_gene_classification_by_species.csv, analytic_isolates_master.csv
source("00_config.R")
out_dir <- file.path(PROJECT_ROOT, "Manuscript", "For Submission"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read_csv(file.path(PATH_OUTPUTS, f), show_col_types = FALSE)
pc <- function(e, l, h) sprintf("%.1f (%.1f to %.1f)", 100 * e, 100 * l, 100 * h)
save_doc <- function(ft_list, file, landscape = FALSE) {
  doc <- read_docx()
  for (ft in ft_list) doc <- body_add_flextable(doc, ft) |> body_add_par("")
  if (landscape) doc <- body_end_section_landscape(doc)
  f <- file.path(out_dir, file); if (file.exists(f)) file.copy(f, sub("\\.docx$", "_prev.docx", f), overwrite = TRUE)
  print(doc, target = f); cat("Written:", f, "\n")
}
style <- function(ft, sz = 8) ft |> theme_booktabs() |> fontsize(size = sz, part = "all") |> autofit()
tlab <- c(explicit_aquaculture = "Explicit farm context (F)", aquatic_animal_related = "Aquatic animal related (F or A)",
          any_seafood_or_aquatic = "Any seafood or aquatic (F, A or R)")
clab <- c(strict_filter = "Current keyword filter", strict_plus_broad_vocabulary = "Keyword filter plus broad vocabulary")

agr <- rd("Table_validation_agreement.csv") |>
  transmute(Measure = measure, `Agreement, %` = sprintf("%.1f", agreement_pct), `Cohen kappa (95% CI)` = sprintf("%.3f (%.3f to %.3f)", kappa, ci_lo, ci_hi))
perf <- rd("Table_validation_performance.csv") |>
  filter(labels == "consensus_extended", scope == "all_records", metric %in% c("sensitivity", "specificity", "ppv", "npv")) |>
  mutate(v = pc(estimate, ci_lo, ci_hi)) |> select(target, classifier, metric, v) |>
  pivot_wider(names_from = metric, values_from = v) |>
  transmute(`Target class` = unname(tlab[target]), Classifier = unname(clab[classifier]), `Sensitivity, % (95% CI)` = sensitivity,
            `Specificity, % (95% CI)` = specificity, `PPV, % (95% CI)` = ppv, `NPV, % (95% CI)` = npv) |>
  arrange(`Target class`)
tax <- rd("Table_validation_by_taxon.csv") |> filter(metric %in% c("sensitivity", "ppv")) |>
  mutate(v = pc(estimate, ci_lo, ci_hi)) |> select(tax_group, target, metric, v) |>
  pivot_wider(names_from = metric, values_from = v) |>
  transmute(`Taxon group` = str_replace_all(tax_group, "_", " and "), `Target class` = unname(tlab[target]),
            `Sensitivity, % (95% CI)` = sensitivity, `PPV, % (95% CI)` = ppv)
comp <- rd("Table_validation_included_composition.csv") |> filter(pct > 0) |>
  transmute(`Class of flagged records` = c(F = "Explicit farm context", A = "Aquatic animal, no farm stated", R = "Retail or market seafood",
                                           O = "Other source", W = "Wild or natural water", H = "Human", U = "Undetermined", N = "Unspecified")[class] |> unname(),
            `Share, % (95% CI)` = sprintf("%.1f (%.1f to %.1f)", pct, ci_lo, ci_hi))
f1 <- list(
  style(flextable(agr)) |> set_caption("Table S1. Validation of the keyword filter. Panel A: agreement between the two reviewers (740 records)."),
  style(flextable(perf)) |> set_caption("Panel B: performance against the consensus label, weighted to the 214,752 eligible records."),
  style(flextable(tax)) |> set_caption("Panel C: performance of the current keyword filter by taxon group."),
  style(flextable(comp)) |> set_caption("Panel D: composition of the 2,361 flagged records (weighted).") |>
    add_footer_lines("PPV, positive predictive value. NPV, negative predictive value. CI, stratified bootstrap 95% CI (2,000 draws). Labels: F farm context, A aquatic animal without farm statement, R retail or market seafood."))
save_doc(f1, "TableS1.docx")

m <- read_csv(file.path(PATH_DATA_PROCESSED, "analytic_isolates_master.csv"), col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(carb = as.logical(carb))
s2 <- m |> filter(carb) |> arrange(collection_year, iso3) |>
  transmute(BioSample, Assembly = assembly, Species = species, Country = country, `Collection year` = collection_year,
            `Isolation source` = isolation_source, `Gene calls` = str_replace_all(carb_calls, "PARTIAL_END_OF_CONTIG", "PARTIAL"),
            `SNP cluster` = coalesce(snp_cluster, "none"), Submitter = str_trunc(submitter, 34), BioProject = coalesce(bioproject, "none"))
ft2 <- style(flextable(s2), 6.5) |> italic(j = "Species") |>
  set_caption("Table S2. Isolates with a carbapenemase gene call (n = 28)") |>
  add_footer_lines("Gene calls from AMRFinderPlus as listed in NCBI Pathogen Detection. PARTIAL: partial gene at the end of a contig. Genotype calls only; phenotypic carbapenem resistance and the genomic location of the gene were not examined.") |>
  fontsize(size = 6.5, part = "footer")
save_doc(list(ft2), "TableS2.docx", landscape = TRUE)

pv <- rd("Table_prevalence_by_definition.csv") |> filter(level == "species") |>
  mutate(d = case_when(definition == "original_any" ~ "any", definition == "nonconserved_confident_90" ~ "nc90",
                       definition == "nonconserved_confident_80" ~ "nc80", definition == "nonconserved_confident_95" ~ "nc95", TRUE ~ NA_character_)) |>
  filter(!is.na(d)) |> select(group, n, d, pct) |> pivot_wider(names_from = d, values_from = pct)
gt <- rd("Table_gene_classification_by_species.csv") |> filter(conserved_90) |> group_by(organism_group) |>
  summarise(conserved = paste0(family, " (", round(pct_of_species_in_database), "%)", collapse = ", "), .groups = "drop")
s3 <- pv |> left_join(gt, by = c("group" = "organism_group")) |> arrange(desc(n)) |>
  transmute(Species = group, Isolates = n, `Any AMR call, %` = sprintf("%.1f", any),
            `Non-conserved, confident, % (80% / 90% / 95% rule)` = sprintf("%.1f / %.1f / %.1f", nc80, nc90, nc95),
            `Species-conserved gene families (% of species isolates in the database)` = coalesce(conserved, "none identified"))
ft3 <- style(flextable(s3), 7) |> italic(j = 1) |> width(j = 5, width = 2.6) |>
  set_caption("Table S3. Resistance determinants by species, and gene families classed as species-conserved") |>
  add_footer_lines(c("A gene family is species-conserved when present in at least the stated share of all isolates of the species in the full NCBI Pathogen Detection data (299,593 records). Alleles are grouped by family.",
                     "Non-conserved: at least one COMPLETE or POINT call for a gene family that is not species-conserved under the stated rule. The 90% rule is the primary definition.")) |>
  fontsize(size = 7, part = "footer")
save_doc(list(ft3), "TableS3.docx")
cat("Script 86 finished.\n")