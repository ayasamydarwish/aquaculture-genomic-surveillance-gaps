# Script index

This index is copied from the header comments of each script. Run the scripts in the numeric order of their file names, from the scripts folder (working directory), unless a header says otherwise.

## 00_config.R

```
00_config.R
```

## 01_ncbi_biosample_extraction.R

```
01_ncbi_biosample_extraction.R
Purpose: pull BioSample metadata for aquaculture-associated isolates of the target genera (defined in 00_config.R) from NCBI, using the public E-utilities API. This gives real collection dates, country/location text, isolation source, and host which is the raw material for the country-year panel.
```

## 02_faostat_aquaculture.R

```
02_faostat_aquaculture.R
Purpose: get FAO aquaculture production statistics for the countries/years in 00_config.R.
aquaculture/fishery statistics are NOT part of FAOSTAT proper (crops/livestock domains only) — they live on FAO's separate FishStat system.
```

## 09 clean ncbi organism contamination.R

```
09_clean_ncbi_organism_contamination.R
Purpose: the NCBI Isolates Browser free-text search pulls in unrelated organisms (confirmed: your Edwardsiella file is 537/886 rows of other genera — E. coli, Salmonella, etc. — because "isolation" as plain text matches broadly). This filters every ncbi_pathogendetection_*.tsv file down to rows whose "Organism group" column genuinely starts with the target genus, and reports exactly how much was dropped from each.
```

## 10 clean ncbi isolates panel.R

```
10_clean_ncbi_isolates_panel.R
Purpose: turn the 4 cleaned NCBI genus files into a country year panel of resistance-gene prevalence in aquaculture-associated isolates, with an explicit, documented attrition trail (this IS the data behind planned Figure 1, the inclusion flow diagram) and a sequencing-effort denominator (total isolates of that genus from that country-year, regardless of source) so raw prevalence isn't confused with how much a country sequences.
```

## 14 clean fishstat production.R

```
14_clean_fishstat_production.R
Purpose: Collapse FishStat aquaculture production data to a country-year total panel.
```

## 50 precise attrition breakdown.R

```
50_precise_attrition_breakdown.R
Purpose: Compute exact mutually exclusive attrition categories and unmatched location strings for isolates.
```

## 57_who_critical_priority_resistance_determinants.R

```
57_who_critical_priority_resistance_determinants.R
Quantify WHO HPCIA resistance determinants, SNP-cluster clonality, and temporal trends across aquaculture isolates.
```

## 58_global_surveillance_capacity_panel.R

```
58_global_surveillance_capacity_panel.R
Purpose: Build a country-year genomic surveillance capacity panel across all target genera and quantify aquaculture sector neglect.
```

## 59_critical_marker_robustness_and_production_crosscheck.R

```
59_critical_marker_robustness_and_production_crosscheck.R
Purpose: Run period-based carbapenemase tests, Firth refits, and aquaculture production vs. sector-ratio cross-checks.
```

## 65_diagnostic_genes_sources_biosample_overlap.R

```
65_diagnostic_genes_sources_biosample_overlap.R
Purpose: Run read-only revision diagnostics covering Plesiomonas records, BioSample overlap, AMR gene prevalence, and excluded isolation sources.
```

## 66_biosample_retrieval_analytic_isolates.R

```
66_biosample_retrieval_analytic_isolates.R
Purpose: Retrieve and merge NCBI BioSample metadata for analytic isolates in resumable batches.
```

## 67_gene_conservation_and_acquired_definitions_v2.R

```
67_gene_conservation_and_acquired_definitions.R
Purpose: Define data-driven species-conserved AMR gene families and compute isolate-level carriage definitions.
```

## 68_sector_gap_taxon_restricted.R

```
68_sector_gap_taxon_restricted.R
Purpose: Recompute aquaculture surveillance-gap metrics using taxon-restricted denominators, exact binomial tests, and FAO cross-checks.
```

## 69_validation_sample_design.R

```
69_validation_sample_design.R
Purpose: Build a stratified, blinded manual-validation sample and labelling guide for the aquaculture keyword filter.
```

## 70_temporal_and_carbapenemase_robustness.R

```
70_temporal_and_carbapenemase_robustness.R
Purpose: Re-evaluate temporal trends on BioSample collection year and test carbapenemase robustness via cut-point scans, Firth models, LOO, resampling, and GLMM.
```

## 73_repository_coverage_check.R

```
73_repository_coverage_check.R
Purpose: Query NCBI BioSample counts for target genera and aquaculture keywords across FAO panel countries to compare against Pathogen Detection.
```

## 74_submitter_campaign_dependence.R

```
74_submitter_campaign_dependence.R
Purpose: Assess submitter-level campaign dependence via LOO Firth models, Mantel-Haenszel period tests, and China shrimp year trends.
```

## 75_effort_model_robustness_loco.R

```
75b_effort_loco_fast_checkpointed.R
 Run cluster robust GLM and checkpointed parallel exchangeable GEE leave one country out checks plus separation and Cook's distance diagnostics.
```

## 77_validation_analysis.R

```
77_validation_analysis.R
Compute inter-reviewer agreement, rule-based consensus, weighted filter performance, and taxon breakdown sheets.
```

## 78_sector_gap_numerator_variants.R

```
78_sector_gap_numerator_variants.R
Recompute sector gap summaries, binomial under-representation tests, and weighted missed record profiles across keyword numerator variants.
```

## 79_build_master_isolate_table.R

```
79_build_master_isolate_table.R
Purpose: Build the master analytic isolate table, public repository isolate list, and data retrieval log.
```

## 80_table1_study_population.R

```
80_table1_study_population.R
Table 1 summarizing the analytic isolate population and AMR determinant carriage with Wilson 95% CIs.
```

## 81_table2_determinants.R

```
81_table2_determinants.R
Table 2 summarizing WHO-priority AMR determinants, prevalence, gene families, and Firth temporal ORs.
```

## 82_figure1_flow_validation.R

```
82_figure1_flow_validation.R
Purpose: Figure 1 record flow from NCBI Pathogen Detection export to analytic set and keyword filter validation.
Input: ncbi_pathogendetection_*_clean.csv, analytic_isolates_master.csv, Table_validation_included_composition.csv, Table_validation_performance.csv
```

## 83_figure3_collection_year.R

```
83_figure3_collection_year.R
Purpose: Figure 3 by BioSample collection year: isolates/countries and carbapenemase prevalence with 95% CIs.
Input: analytic_isolates_master.csv
```

## 84_figure4_sector_gap.R

```
84_figure4_sector_gap.R
Purpose: Figure 4 aquaculture sector gap: major FAO producers and country-level share of fish- and shrimp-associated genomes.
Input: Table_sector_gap_country_d2.csv, Table_sector_gap_variants_country.csv, fishstat_country_year_panel.csv
```

## 85_figure2_map_prevalence.R

```
85_figure2_map_prevalence.R
Figure 2 world map of isolate counts and non-conserved resistance prevalence with 95% CIs.
Input: analytic_isolates_master.csv
```

## 86_supplementary_tables.R

```
86_supplementary_tables.R
Supplementary Tables S1 to S3.
Input: Table_validation_*.csv, Table_prevalence_by_definition.csv, Table_gene_classification_by_species.csv, analytic_isolates_master.csv
```

## 87_supplementary_figures.R

```
87_supplementary_figures.R
S2 sequencing effort (GLM, GEE, LOCO), S3 sector-gap sensitivity, and S1 conversion
Input: Table_effort_models_by_definition.csv, Table_effort_loco.csv, Table_sector_gap_variants_summary.csv, Table_sector_gap_summary_by_set_threshold.csv
```

## 90_export_keyword_lists.R

```
90_export_keyword_lists.R
Purpose: Export keyword filter reference list and verify term consistency across config and analysis scripts.
Input: 00_config.R, 10 clean ncbi isolates panel.R, 69_validation_sample_design.R, 78_sector_gap_numerator_variants.R
```

