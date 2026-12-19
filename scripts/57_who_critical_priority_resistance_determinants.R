# 57_who_critical_priority_resistance_determinants.R
# Quantify WHO HPCIA resistance determinants, SNP-cluster clonality, and temporal trends across aquaculture isolates.

library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tibble)
library(logistf)

path_processed <- "../Data/processed"
path_out       <- "../Outputs"

iso <- read_csv(file.path(path_processed, "ncbi_isolates_analytic_isolate_level.csv"),
                show_col_types = FALSE)

cy_panel <- read_csv(file.path(path_processed, "ncbi_country_year_panel.csv"),
                     show_col_types = FALSE) %>%
  select(iso3, year, n_isolates_any_source_all_genera)

gene_patterns <- list(
  carbapenemase = "bla(NDM(-\\d+)?|VIM(-\\d+)?|IMP(-\\d+)?|KPC(-\\d+)?|OXA-48|OXA-181|OXA-232|OXA-204|OXA-244|OXA-162)(=|\\b)",
  esbl          = "bla(CTX-M(-\\d+)?|VEB(-\\d+)?|PER(-\\d+)?|GES(-\\d+)?)(=|\\b)",
  ampc          = "bla(CMY(-\\d+)?|DHA(-\\d+)?|FOX(-\\d+)?|ACT(-\\d+)?|MIR(-\\d+)?)(=|\\b)"
)

iso <- iso %>%
  mutate(
    amr_text             = coalesce(`AMR genotypes`, ""),
    has_carbapenemase    = str_detect(amr_text, gene_patterns$carbapenemase),
    has_esbl             = str_detect(amr_text, gene_patterns$esbl),
    has_ampc             = str_detect(amr_text, gene_patterns$ampc),
    has_cephalosporin_R  = has_esbl | has_ampc,
    has_quinolone_R      = has_quinolone_acquired,
    has_any_who_critical = has_carbapenemase | has_cephalosporin_R | has_quinolone_R
  ) %>%
  left_join(cy_panel, by = c("iso3", "year")) %>%
  mutate(log_effort = log(n_isolates_any_source_all_genera + 1))

tab_genus <- iso %>%
  group_by(source_genus_query) %>%
  summarise(n = n(),
            n_carbapenemase   = sum(has_carbapenemase),
            n_cephalosporin_R = sum(has_cephalosporin_R),
            n_quinolone_R     = sum(has_quinolone_R),
            n_any_critical    = sum(has_any_who_critical),
            pct_any_critical  = round(100 * mean(has_any_who_critical), 1),
            .groups = "drop")
write_csv(tab_genus, file.path(path_out, "Table_WHOcritical_prevalence_by_genus.csv"))

tab_country <- iso %>%
  group_by(iso3) %>%
  summarise(n = n(),
            n_carbapenemase   = sum(has_carbapenemase),
            n_cephalosporin_R = sum(has_cephalosporin_R),
            n_quinolone_R     = sum(has_quinolone_R),
            n_any_critical    = sum(has_any_who_critical),
            .groups = "drop") %>%
  filter(n_any_critical > 0) %>%
  arrange(desc(n_any_critical))
write_csv(tab_country, file.path(path_out, "Table_WHOcritical_prevalence_by_country.csv"))

tab_year <- iso %>%
  group_by(year) %>%
  summarise(n = n(),
            n_carbapenemase   = sum(has_carbapenemase),
            n_cephalosporin_R = sum(has_cephalosporin_R),
            n_quinolone_R     = sum(has_quinolone_R),
            n_any_critical    = sum(has_any_who_critical),
            .groups = "drop")
write_csv(tab_year, file.path(path_out, "Table_WHOcritical_prevalence_by_year.csv"))

genus_files <- c(
  Aeromonas     = file.path(path_processed, "ncbi_pathogendetection_Aeromonas_clean.csv"),
  Vibrio        = file.path(path_processed, "ncbi_pathogendetection_Vibrio_clean.csv"),
  Edwardsiella  = file.path(path_processed, "ncbi_pathogendetection_Edwardsiella_clean.csv"),
  Streptococcus = file.path(path_processed, "ncbi_pathogendetection_Streptococcus_clean.csv")
)

cluster_lookup <- map_dfr(genus_files, function(f) {
  read_csv(f, show_col_types = FALSE) %>% select(BioSample, `SNP cluster`)
}, .id = "source_genus_query")

critical_iso <- iso %>%
  filter(has_any_who_critical) %>%
  left_join(cluster_lookup, by = c("source_genus_query", "BioSample"))

write_csv(critical_iso %>%
            select(source_genus_query, iso3, year, BioSample, `SNP cluster`,
                   `Isolation source`, has_carbapenemase, has_cephalosporin_R, has_quinolone_R),
          file.path(path_out, "Table_WHOcritical_clonality_check.csv"))

dedup_ids <- critical_iso %>%
  mutate(cluster_key = ifelse(is.na(`SNP cluster`), BioSample, `SNP cluster`)) %>%
  group_by(cluster_key) %>%
  slice(1) %>%
  ungroup() %>%
  pull(BioSample)

iso <- iso %>%
  mutate(is_dedup_representative = !has_any_who_critical | (BioSample %in% dedup_ids))

fit_models <- function(data, label) {
  m_carb <- logistf(has_carbapenemase ~ year + log_effort, data = data)
  m_ceph <- glm(has_cephalosporin_R ~ year + log_effort, data = data, family = binomial)
  m_quin <- glm(has_quinolone_R ~ year + log_effort, data = data, family = binomial)
  
  tibble(
    dataset   = label,
    outcome   = c("carbapenemase (Firth)", "cephalosporin_R (GLM)", "quinolone_R (GLM)"),
    year_coef = c(coef(m_carb)["year"], coef(m_ceph)["year"], coef(m_quin)["year"]),
    year_p    = c(m_carb$prob["year"],
                  summary(m_ceph)$coefficients["year", "Pr(>|z|)"],
                  summary(m_quin)$coefficients["year", "Pr(>|z|)"]),
    n = nrow(data)
  )
}

model_comparison <- bind_rows(
  fit_models(iso, "raw (all isolates)"),
  fit_models(iso %>% filter(is_dedup_representative), "cluster-deduplicated")
)
write_csv(model_comparison, file.path(path_out, "Table_WHOcritical_trend_models.csv"))