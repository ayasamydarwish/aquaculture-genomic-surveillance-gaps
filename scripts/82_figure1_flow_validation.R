# 82_figure1_flow_validation.R
# Purpose: Figure 1 record flow from NCBI Pathogen Detection export to analytic set and keyword filter validation.
# Input: ncbi_pathogendetection_*_clean.csv, analytic_isolates_master.csv, Table_validation_included_composition.csv, Table_validation_performance.csv
source("00_config.R")
pick <- function(nms, pattern) { h <- nms[str_detect(nms, regex(pattern, ignore_case = TRUE))]; if (length(h)) h[1] else NA_character_ }

fs <- list.files(PATH_DATA_PROCESSED, pattern = "^ncbi_pathogendetection_.*_clean\\.csv$", full.names = TRUE)
fr <- bind_rows(lapply(fs, function(f) {
  x <- read_csv(f, col_types = cols(.default = "c"), show_col_types = FALSE); nm <- names(x)
  tibble(location = x[[pick(nm, "^location$")]], create_date = x[[pick(nm, "^create date$")]])
}))
fr <- fr |> mutate(iso3 = countrycode(str_trim(str_split_fixed(location, ":", 2)[, 1]), "country.name", "iso3c", warn = FALSE),
                   year = as.integer(str_extract(create_date, "^\\d{4}")))
n_total <- nrow(fr); n_country <- sum(!is.na(fr$iso3))
n_window <- sum(!is.na(fr$iso3) & !is.na(fr$year) & fr$year >= STUDY_START_YEAR & fr$year <= STUDY_END_YEAR)
n_flag <- nrow(read_csv(file.path(PATH_DATA_PROCESSED, "analytic_isolates_master.csv"), col_select = BioSample, show_col_types = FALSE))
fmt <- function(x) format(x, big.mark = ",")

comp <- read_csv(file.path(PATH_OUTPUTS, "Table_validation_included_composition.csv"), show_col_types = FALSE) |>
  filter(pct > 0)
perf <- read_csv(file.path(PATH_OUTPUTS, "Table_validation_performance.csv"), show_col_types = FALSE) |>
  filter(labels == "consensus_extended", classifier == "strict_filter", scope == "all_records",
         target == "aquatic_animal_related", metric %in% c("sensitivity", "ppv"))
pf <- function(mt) { r <- perf |> filter(metric == mt); sprintf("%.0f%% (%.0f to %.0f)", 100 * r$estimate, 100 * r$ci_lo, 100 * r$ci_hi) }

box <- function(x0, x1, y0, y1, txt, fill, col) list(
  annotate("rect", xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = fill, colour = col, linewidth = 0.8),
  annotate("text", x = (x0 + x1) / 2, y = (y0 + y1) / 2, label = txt, size = 3.2, lineheight = 1.05))
arrow_v <- function(x, y0, y1) annotate("segment", x = x, xend = x, y = y0, yend = y1, linewidth = 0.7,
                                        colour = "#1B4F72", arrow = arrow(length = unit(0.18, "cm")))
arrow_h <- function(x0, x1, y) annotate("segment", x = x0, xend = x1, y = y, yend = y, linewidth = 0.7,
                                        colour = "#A6392F", arrow = arrow(length = unit(0.18, "cm")))
blue <- "#EAF1F8"; red <- "#FCEDEC"
pA <- ggplot() + coord_cartesian(xlim = c(0, 10), ylim = c(0, 13.6), expand = FALSE) +
  box(0.2, 5.4, 11.3, 13.2, paste0("Records for Aeromonas, Edwardsiella,\nStreptococcus and Vibrio\nn = ", fmt(n_total)), blue, "#1B4F72") +
  arrow_v(2.8, 11.3, 10.1) +
  box(0.2, 5.4, 8.2, 10.1, paste0("Records with a resolvable country\nn = ", fmt(n_country)), blue, "#1B4F72") +
  arrow_v(2.8, 8.2, 7.0) +
  box(0.2, 5.4, 5.1, 7.0, paste0("Records with a record year in\n", STUDY_START_YEAR, " to ", STUDY_END_YEAR, ", n = ", fmt(n_window)), blue, "#1B4F72") +
  arrow_v(2.8, 5.1, 3.9) +
  box(0.2, 5.4, 2.0, 3.9, paste0("Records flagged by the fish and\nshrimp keyword filter\nn = ", fmt(n_flag)), blue, "#1B4F72") +
  arrow_h(5.4, 6.1, 10.7) + arrow_h(5.4, 6.1, 7.6) + arrow_h(5.4, 6.1, 4.5) +
  box(6.1, 9.9, 10.1, 11.3, paste0("Excluded: country not\nresolvable, n = ", fmt(n_total - n_country)), red, "#A6392F") +
  box(6.1, 9.9, 7.0, 8.2, paste0("Excluded: record year outside\n", STUDY_START_YEAR, " to ", STUDY_END_YEAR, ", n = ", fmt(n_country - n_window)), red, "#A6392F") +
  box(6.1, 9.9, 3.9, 5.1, paste0("Excluded: no keyword\nmatch, n = ", fmt(n_window - n_flag)), red, "#A6392F") +
  annotate("text", x = 0.2, y = 0.8, hjust = 0, size = 3.2, lineheight = 1.15,
           label = paste0("Filter performance against manual review (aquatic-animal target):\n",
                          "positive predictive value ", pf("ppv"), "; sensitivity ", pf("sensitivity"))) +
  labs(title = "A. Record flow") + theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 12), plot.margin = margin(5, 5, 5, 5))

lv <- c(F = "Explicit farm context", A = "Aquatic animal, no farm stated", R = "Retail or market seafood",
        W = "Wild or natural water", H = "Human", O = "Other source", U = "Undetermined")
comp <- comp |> mutate(label = factor(lv[class], levels = rev(unname(lv[class]))))
pB <- ggplot(comp, aes(y = label, x = pct)) +
  geom_col(fill = "#1B4F72", width = 0.45, orientation = "y") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.18, colour = "grey30", orientation = "y") +
  geom_text(aes(x = ci_hi, label = sprintf("%.1f%%", pct)), hjust = -0.2, size = 3.4) +
  geom_text(aes(x = 0, label = label), hjust = 0, vjust = -1.9, size = 3.4, colour = "grey15") +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(title = "B. What the flagged records are (manual review, weighted)", x = "Share of the flagged records (%)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(), axis.text.y = element_blank())

fig <- pA / pB + plot_layout(heights = c(1.45, 1))
for (d in c(PATH_OUTPUTS, file.path(PROJECT_ROOT, "Manuscript", "For Submission"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(d, "Figure1.jpg"), fig, width = 7.5, height = 9, dpi = 300, bg = "white", device = "jpeg", quality = 95)
}
cat("Counts used:", n_total, n_country, n_window, n_flag, "\nFigure1.jpg written.\n")