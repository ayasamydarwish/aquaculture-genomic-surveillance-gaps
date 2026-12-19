# 87_supplementary_figures.R
# S2 sequencing effort (GLM, GEE, LOCO), S3 sector-gap sensitivity, and S1 conversion
# Input: Table_effort_models_by_definition.csv, Table_effort_loco.csv, Table_sector_gap_variants_summary.csv, Table_sector_gap_summary_by_set_threshold.csv
source("00_config.R")
rd <- function(f) read_csv(file.path(PATH_OUTPUTS, f), show_col_types = FALSE)
save2 <- function(p, name, w, h) for (d in c(PATH_OUTPUTS, file.path(PROJECT_ROOT, "Manuscript", "For Submission"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(d, name), p, width = w, height = h, dpi = 300, bg = "white", device = "jpeg", quality = 95) }
th <- theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 11), plot.title.position = "plot", panel.grid.minor = element_blank())

oc <- c(orig_acquired = "Earlier definition (any acquired call)", nc_conf_90 = "Non-conserved, confident call")
ef <- c(lg_all = "All genera, any source", lg_all_clean = "All genera, minus flagged isolates", lg_d2_clean = "Taxon-restricted, minus flagged isolates")
a <- rd("Table_effort_models_by_definition.csv") |>
  filter((outcome == "orig_acquired" & effort == "lg_all") | outcome == "nc_conf_90") |>
  mutate(row = paste0(oc[outcome], " | ", ef[effort]), method = factor(method, levels = c("Pooled GLM naive SE", "Cluster-robust GLM", "GEE exchangeable", "Firth penalised")))
pA <- ggplot(a, aes(estimate, row, colour = method, shape = method)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.25, orientation = "y", position = position_dodge(width = 0.7)) +
  geom_point(size = 2.4, position = position_dodge(width = 0.7)) +
  scale_colour_manual(values = c("#AAB7B8", "#1B4F72", "#A6392F", "#117A65"), name = NULL) +
  scale_shape_discrete(name = NULL) + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(title = "A. Effort coefficient by outcome definition, effort measure and method", x = "Log-odds per unit of log sequencing effort", y = NULL) +
  th + theme(legend.position = "bottom", axis.text.y = element_text(size = 8))
lo <- rd("Table_effort_loco.csv") |> filter(outcome == "nc_conf_90", effort == "lg_d2_clean") |>
  mutate(country = countrycode(removed, "iso3c", "country.name", warn = FALSE, custom_match = c(HKG = "Hong Kong SAR China")))
lo <- lo |> group_by(method) |> arrange(estimate, .by_group = TRUE) |> mutate(ord = row_number()) |> ungroup()
pB <- ggplot(lo, aes(estimate, reorder(paste(country, method), ord), colour = removed == "CHN")) +
  geom_vline(aes(xintercept = estimate_full), colour = "grey40") + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 1.8) + facet_wrap(~ method, scales = "free") +
  scale_y_discrete(labels = function(x) str_remove(x, " (Cluster-robust GLM|GEE exchangeable)$")) +
  scale_colour_manual(values = c("FALSE" = "#1B4F72", "TRUE" = "#A6392F"), labels = c("Other countries", "China removed"), name = NULL) +
  labs(title = "B. Leave-one-country-out (primary model); the line marks the full-data estimate", x = "Effort coefficient after removing the country", y = NULL) +
  th + theme(legend.position = "bottom", axis.text.y = element_text(size = 6))
save2(pA / pB + plot_layout(heights = c(1, 2.2)), "FigureS2.jpg", 9, 12)

vl <- c(strict = "Current keyword filter", broad = "Plus broad vocabulary", broad_animal = "Plus fish, shrimp and tissue terms only")
v <- rd("Table_sector_gap_variants_summary.csv") |> mutate(variant = factor(vl[variant], levels = vl))
pA3 <- ggplot(v, aes(factor(min_isolates), pct_zero, colour = variant)) +
  geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c("#1B4F72", "#A6392F", "#117A65"), name = NULL) +
  labs(title = "A. Countries with no flagged isolate, by keyword definition", x = "Minimum genomes of the same taxa per country", y = "Countries with none flagged (%)") +
  th + theme(legend.position = "bottom")
sl <- c(d0 = "All four genera", d1 = "Without Streptococcus", d2 = "Without Streptococcus and V. cholerae", d3 = "d2 plus S. iniae", d4 = "d2, informative source only")
s <- rd("Table_sector_gap_summary_by_set_threshold.csv") |> mutate(set = factor(sl[set], levels = sl))
pB3 <- ggplot(s, aes(factor(min_isolates), pct_zero, colour = set)) +
  geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(width = 0.7)) +
  scale_colour_brewer(palette = "Dark2", name = NULL) + guides(colour = guide_legend(nrow = 2)) +
  labs(title = "B. Effect of the denominator on countries with none flagged", x = "Minimum genomes per country", y = "Countries with none flagged (%)") +
  th + theme(legend.position = "bottom")
save2(pA3 / pB3, "FigureS3.jpg", 8, 10)
cat("FigureS2.jpg and FigureS3.jpg written.\nScript 87 finished.\n")