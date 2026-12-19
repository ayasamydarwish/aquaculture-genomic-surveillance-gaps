# 85_figure2_map_prevalence.R
# Figure 2 world map of isolate counts and non-conserved resistance prevalence with 95% CIs.
# Input: analytic_isolates_master.csv
source("00_config.R")
MIN_N_B <- 10
TIFF_DPI <- 600

wilson <- function(x, n) as.numeric(suppressWarnings(prop.test(x, n, correct = FALSE))$conf.int)
m <- read_csv(file.path(PATH_DATA_PROCESSED, "analytic_isolates_master.csv"), col_types = cols(.default = "c"), show_col_types = FALSE) |>
  mutate(nc = as.logical(nc_conf_90))
cs <- m |> group_by(iso3) |> summarise(n = n(), x = sum(nc), .groups = "drop") |>
  mutate(pct = 100 * x / n,
         lo = 100 * map2_dbl(x, n, ~ wilson(.x, .y)[1]), hi = 100 * map2_dbl(x, n, ~ wilson(.x, .y)[2]),
         country = countrycode(iso3, "iso3c", "country.name", warn = FALSE, custom_match = c(HKG = "Hong Kong SAR China")))

wm <- map_data("world")
cent <- wm |> group_by(region, group) |> summarise(np = n(), lon = mean(range(long)), lat = mean(range(lat)), .groups = "drop") |>
  group_by(region) |> slice_max(np, n = 1, with_ties = FALSE) |> ungroup() |>
  mutate(iso3 = countrycode(region, "country.name", "iso3c", warn = FALSE)) |>
  filter(!is.na(iso3)) |> distinct(iso3, .keep_all = TRUE) |> select(iso3, lon, lat)
pts <- cs |> left_join(cent, by = "iso3")
miss <- pts |> filter(is.na(lon))
if (nrow(miss) > 0) {
  message("No map centroid for: ", paste(miss$iso3, collapse = ", "), " (kept in panel B, not drawn on the map)")
}
cat("Countries:", nrow(cs), "| drawn on map:", sum(!is.na(pts$lon)), "\n")

grad <- scale_colour_gradient(low = "#F9E79F", high = "#943126", limits = c(0, 100),
                              name = "Isolates with a non-conserved\nresistance determinant (%)")
pA <- ggplot() +
  geom_polygon(data = wm, aes(long, lat, group = group), fill = "#F2F3F4", colour = "white", linewidth = 0.1) +
  geom_point(data = pts |> filter(!is.na(lon)) |> arrange(desc(n)), aes(lon, lat, size = n, colour = pct), alpha = 0.85) +
  grad + scale_size_continuous(range = c(2, 12), trans = "log10", breaks = c(1, 10, 100, 1000), name = "Isolates") +
  coord_fixed(1.3, ylim = c(-58, 85)) + theme_void(base_size = 11) +
  labs(title = "A. Fish- and shrimp-associated isolates by country") +
  theme(plot.title = element_text(face = "bold", size = 12), plot.title.position = "plot", legend.position = "right", plot.margin = margin(5, 5, 5, 5))

b <- cs |> filter(n >= MIN_N_B) |> arrange(pct) |>
  mutate(label = paste0(country, " (n=", format(n, big.mark = ","), ")"), label = factor(label, levels = label))
pB <- ggplot(b, aes(pct, label)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, colour = "grey40", orientation = "y") +
  geom_point(aes(colour = pct), size = 3) + grad +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(title = paste0("B. Prevalence with 95% CIs (at least ", MIN_N_B, " isolates)"),
       x = "Isolates with a non-conserved resistance determinant (%)", y = NULL) +
  theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 12), plot.title.position = "plot",
                                        panel.grid.minor = element_blank(), legend.position = "none")
fig <- pA / pB + plot_layout(heights = c(1, 1.6))

dirs <- c(PATH_OUTPUTS, file.path(PROJECT_ROOT, "Manuscript", "For Submission"))
for (d in dirs) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(d, "Figure2.jpg"), fig, width = 8, height = 11, dpi = 300, bg = "white", device = "jpeg", quality = 95)
  ggsave(file.path(d, "Figure2.tiff"), fig, width = 8, height = 11, dpi = TIFF_DPI, bg = "white", device = "tiff", compression = "lzw")
}
cat("Panel B countries:", nrow(b), "\nFigure2.jpg and Figure2.tiff written.\n")