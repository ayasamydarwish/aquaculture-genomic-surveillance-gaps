# 84_figure4_sector_gap.R
# Purpose: Figure 4 aquaculture sector gap: major FAO producers and country-level share of fish- and shrimp-associated genomes.
# Input: Table_sector_gap_country_d2.csv, Table_sector_gap_variants_country.csv, fishstat_country_year_panel.csv
source("00_config.R")
MIN_N_LABEL <- 10

cty <- read_csv(file.path(PATH_OUTPUTS, "Table_sector_gap_country_d2.csv"), show_col_types = FALSE) |>
  left_join(read_csv(file.path(PATH_OUTPUTS, "Table_sector_gap_variants_country.csv"), show_col_types = FALSE) |>
              select(iso3, below_broad_animal, x_broad_animal), by = "iso3")
fao <- read_csv(file.path(PATH_DATA_PROCESSED, "fishstat_country_year_panel.csv"), show_col_types = FALSE) |>
  group_by(iso3) |> summarise(production = mean(total_aquaculture_production, na.rm = TRUE), .groups = "drop") |>
  arrange(desc(production)) |> mutate(rank = row_number(), country = countrycode(iso3, "iso3c", "country.name", warn = FALSE))

a <- fao |> left_join(cty |> select(iso3, n, aq, share_pct, ci_lo, ci_hi), by = "iso3") |>
  mutate(n = coalesce(n, 0L), aq = coalesce(aq, 0L),
         label = if_else(n == 0, "no genomes of these taxa", paste0(aq, " of ", n)),
         country = factor(country, levels = rev(country)))
pA <- ggplot(a, aes(country, share_pct)) +
  geom_col(fill = "#1B4F72", width = 0.65, na.rm = TRUE) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.2, colour = "grey30", na.rm = TRUE) +
  geom_text(aes(y = coalesce(ci_hi, 0), label = label), hjust = -0.1, size = 3.2, colour = "grey20") +
  coord_flip(clip = "off") + scale_y_continuous(limits = c(0, 118), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(title = "A. Major producers, ranked by aquaculture production",
       x = NULL, y = "Fish- and shrimp-associated isolates as % of all genomes of the same taxa") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

b <- cty |> filter(n >= 1) |>
  mutate(status = case_when(significantly_below ~ "Fewer than expected",
                            n >= MIN_N_LABEL & aq == 0 ~ "None found, not different from chance",
                            TRUE ~ "Other countries"))
egy <- fao |> filter(iso3 == "EGY")
lab <- b |> filter(significantly_below | (n >= MIN_N_LABEL & aq == 0) | iso3 %in% fao$iso3[1:2])
pB <- ggplot(b, aes(n, share_pct)) +
  geom_point(aes(colour = status, size = status), alpha = 0.85) +
  geom_text_repel(data = lab, aes(label = country), size = 3, colour = "grey20", max.overlaps = Inf, seed = 1,
                  segment.size = 0.3, box.padding = 0.6, point.padding = 0.35, force = 4, force_pull = 0.5, min.segment.length = 0) +
  scale_x_log10(labels = label_number(big.mark = ","), breaks = c(1, 10, 100, 1000, 10000)) +
  scale_y_sqrt(breaks = c(0, 1, 5, 10, 25, 50, 100), expand = expansion(mult = c(0.02, 0.05))) +
  scale_colour_manual(values = c("Fewer than expected" = "#A6392F", "None found, not different from chance" = "#E59866", "Other countries" = "#1B4F72"), name = NULL) +
  scale_size_manual(values = c("Fewer than expected" = 3, "None found, not different from chance" = 2.4, "Other countries" = 1.8), guide = "none") +
  labs(title = "B. Share of fish- and shrimp-associated isolates by total genomes per country",
       x = "Genomes of the same taxa, any source (log scale)", y = "Fish- and shrimp-associated isolates (%)",
       caption = if (nrow(egy) == 1) paste0("Egypt (FAO production rank ", egy$rank, ") has no genomes of these taxa and is not plotted.") else NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12), legend.position = "bottom", panel.grid.minor = element_blank())

fig <- pA / pB + plot_layout(heights = c(1, 1.25))
for (d in c(PATH_OUTPUTS, file.path(PROJECT_ROOT, "Manuscript", "For Submission"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(d, "Figure4.jpg"), fig, width = 9, height = 11.5, dpi = 300, bg = "white", device = "jpeg", quality = 95)
}
cat("Countries plotted in B:", nrow(b), "| below expected:", sum(b$significantly_below), "\nFigure4.jpg written.\n")