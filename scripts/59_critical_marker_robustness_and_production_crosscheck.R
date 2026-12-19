# 59_critical_marker_robustness_and_production_crosscheck.R
# Purpose: Run period-based carbapenemase tests, Firth refits, and aquaculture production vs. sector-ratio cross-checks.

library(dplyr)
library(readr)
library(stringr)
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
  carbapenemase = "bla(NDM(-\\d+)?|VIM(-\\d+)?|IMP(-\\d+)?|KPC(-\\d+)?|OXA-48|OXA-181|OXA-232|OXA-204|OXA-244|OXA-162)(=|\\b)"
)

iso <- iso %>%
  mutate(amr_text = coalesce(`AMR genotypes`, ""),
         has_carbapenemase = str_detect(amr_text, gene_patterns$carbapenemase)) %>%
  left_join(cy_panel, by = c("iso3", "year")) %>%
  mutate(log_effort = log(n_isolates_any_source_all_genera + 1),
         period = if_else(year >= 2024, "2024_2025", "2010_2023"))

period_tab <- table(iso$period, iso$has_carbapenemase)
period_test <- fisher.test(period_tab)

period_summary <- iso %>%
  group_by(period) %>%
  summarise(n = n(), n_carbapenemase = sum(has_carbapenemase),
            pct = round(100 * mean(has_carbapenemase), 2),
            .groups = "drop") %>%
  mutate(fisher_p = period_test$p.value,
         fisher_OR = unname(period_test$estimate))

write_csv(period_summary, file.path(path_out, "Table_carbapenemase_period_test.csv"))

m_carb_fix <- logistf(has_carbapenemase ~ year + log_effort, data = iso,
                      control = logistf.control(maxit = 1000, maxstep = 5))

firth_refit <- tibble(term = names(coef(m_carb_fix)),
                      coef = coef(m_carb_fix),
                      p = m_carb_fix$prob,
                      converged = m_carb_fix$iter[1] < 1000)
write_csv(firth_refit, file.path(path_out, "Table_carbapenemase_firth_refit.csv"))

sector_summary <- read_csv(file.path(path_out, "Table_sector_neglect_country_summary.csv"),
                           show_col_types = FALSE) %>%
  arrange(desc(total_isolates)) %>%
  mutate(capacity_rank = row_number())

fishstat <- read_csv(file.path(path_processed, "fishstat_country_year_panel.csv"),
                     show_col_types = FALSE) %>%
  group_by(iso3) %>%
  summarise(total_production_2010_2024 = sum(total_aquaculture_production, na.rm = TRUE),
            .groups = "drop")

crosscheck <- fishstat %>%
  left_join(sector_summary, by = "iso3") %>%
  mutate(total_isolates             = coalesce(total_isolates, 0),
         total_aquaculture_isolates = coalesce(total_aquaculture_isolates, 0),
         sector_ratio_overall       = coalesce(sector_ratio_overall, 0),
         capacity_rank_of_141       = capacity_rank) %>%
  select(iso3, total_production_2010_2024, total_isolates, total_aquaculture_isolates,
         sector_ratio_overall, capacity_rank_of_141) %>%
  arrange(desc(total_production_2010_2024))

write_csv(crosscheck, file.path(path_out, "Table_production_sector_ratio_crosscheck.csv"))