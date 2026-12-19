# 83_figure3_collection_year.R
# Purpose: Figure 3 by BioSample collection year: isolates/countries and carbapenemase prevalence with 95% CIs.
# Input: analytic_isolates_master.csv
source("00_config.R")
FIRST_YEAR_A <- 2005
FIRST_YEAR_B <- FIRST_YEAR_A
MIN_N_YEAR   <- 20

wilson <- function(x, n) as.numeric(suppressWarnings(prop.test(x, n, correct = FALSE))$conf.int)
m <- read_csv(file.path(PATH_DATA_PROCESSED, "analytic_isolates_master.csv"), col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(carb = as.logical(carb), collection_year = as.integer(collection_year))
cat("Isolates with no collection year:", sum(is.na(m$collection_year)),
    "| collected before", FIRST_YEAR_A, ":", sum(m$collection_year < FIRST_YEAR_A, na.rm = TRUE), "\n")

cov <- m |> filter(!is.na(collection_year), collection_year >= FIRST_YEAR_A) |>
  group_by(collection_year) |> summarise(isolates = n(), countries = n_distinct(iso3), .groups = "drop")
sc <- max(cov$isolates) / max(cov$countries)
pA <- ggplot(cov, aes(collection_year, isolates)) +
  geom_col(fill = "#AED6F1", colour = "#1B4F72", width = 0.75) +
  geom_line(aes(y = countries * sc), colour = "#A6392F", linewidth = 1) +
  geom_point(aes(y = countries * sc), colour = "#A6392F", size = 2) +
  scale_y_continuous("Isolates (bars)", sec.axis = sec_axis(~ . / sc, name = "Countries (line)")) +
  scale_x_continuous(breaks = seq(FIRST_YEAR_A, max(cov$collection_year), 2)) +
  labs(title = "A. Public genomes by year of collection", x = "Collection year") +
  theme_minimal(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 12), panel.grid.minor = element_blank())

top2 <- m |> filter(carb) |> count(submitter_norm, sort = TRUE) |> slice_head(n = 2) |> pull(submitter_norm)
cat("Submitters with most carbapenemase-positive isolates:", paste(top2, collapse = " | "), "\n")
by_year <- function(d, label) d |> filter(!is.na(collection_year), collection_year >= FIRST_YEAR_B) |>
  group_by(collection_year) |> summarise(n = n(), x = sum(carb), .groups = "drop") |>
  filter(n >= MIN_N_YEAR) |> mutate(set = label)
b <- bind_rows(by_year(m, "All isolates"),
               by_year(m |> filter(!submitter_norm %in% top2), "Without the two submitters with most positives")) |>
  mutate(pct = 100 * x / n, lo = 100 * map2_dbl(x, n, ~ wilson(.x, .y)[1]), hi = 100 * map2_dbl(x, n, ~ wilson(.x, .y)[2]))
print(as.data.frame(b |> mutate(across(c(pct, lo, hi), ~ round(.x, 1)))), row.names = FALSE)
nlab <- b |> filter(set == "All isolates")
pB <- ggplot(b, aes(collection_year, pct, colour = set)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.5) +
  geom_text(data = nlab |> filter(x > 0), aes(y = hi, label = paste0(x, "/", n)), vjust = -0.7, size = 3, colour = "#A6392F", show.legend = FALSE) +
  geom_text(data = nlab, aes(x = collection_year, y = -2.2, label = paste0("n=", n)), inherit.aes = FALSE, size = 2.7, colour = "grey30") +
  scale_colour_manual(values = c("All isolates" = "#A6392F", "Without the two submitters with most positives" = "#1B4F72"), name = NULL) +
  scale_x_continuous(breaks = sort(unique(b$collection_year))) +
  scale_y_continuous(breaks = seq(0, 20, 5)) + coord_cartesian(ylim = c(-3, 21), clip = "off") +
  labs(title = "B. Carbapenemase gene detection by year of collection", x = "Collection year",
       y = "Isolates with a carbapenemase gene (%)",
       caption = paste0("Red labels: positive isolates/all isolates. n: all isolates that year. Years with fewer than ", MIN_N_YEAR, " isolates are not shown.")) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12), legend.position = "bottom", panel.grid.minor = element_blank())

fig <- pA / pB + plot_layout(heights = c(1, 1.15))
for (d in c(PATH_OUTPUTS, file.path(PROJECT_ROOT, "Manuscript", "For Submission"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(d, "Figure3.jpg"), fig, width = 8, height = 9, dpi = 300, bg = "white", device = "jpeg", quality = 95)
}
cat("Figure3.jpg written.\n")