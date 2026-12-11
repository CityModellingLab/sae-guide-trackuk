# =====================================================================
#  Paper figures: outcome distribution and area-level auxiliary data
# =====================================================================
#  Run from the project root: Rscript assets/paper/make_paper_figures.R
#  For each figure it writes to assets/paper/outputs/:
#    .eps  vector, for journal submission (no transparency, so EPS stays vector)
#    .tiff 600 dpi, LZW-compressed, for journals that ask for raster artwork
#    .pdf  vector, for the LaTeX manuscript
#    .png  quick preview
# =====================================================================

library(dplyr)
library(readr)
library(stringr)
library(sf)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(scales)

base_path <- here::here("data")
out_dir <- here::here("assets", "paper", "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
publication_dpi <- 600

# Save one figure in all formats
save_figure <- function(plot, name, width, height) {
  path <- function(ext) file.path(out_dir, paste0(name, ".", ext))
  # EPS through cairo: embeds fonts and supports all characters
  ggsave(path("eps"), plot, width = width, height = height,
         device = cairo_ps, fallback_resolution = publication_dpi)
  ggsave(path("tiff"), plot, width = width, height = height,
         dpi = publication_dpi, compression = "lzw", bg = "white")
  ggsave(path("pdf"), plot, width = width, height = height)
  ggsave(path("png"), plot, width = width, height = height, dpi = 200, bg = "white")
}

# ---- Data -------------------------------------------------------------------
active_travel <- read_csv(
  file.path(base_path, "clean", "data_active_travel.csv"),
  show_col_types = FALSE
)

area_predictors <- read_csv(
  file.path(base_path, "clean", "areapred_freqcyc.csv"),
  show_col_types = FALSE
)

msoa_boundaries <- st_read(
  file.path(base_path, "boundaries-msoa.geojson"),
  quiet = TRUE
) |>
  rename(area_id = MSOA21CD) |>
  filter(str_starts(area_id, "W")) |>
  st_transform(27700) |>                       # British National Grid
  left_join(area_predictors, by = "area_id")

# Cities and larger towns used as reference points (approximate centres)
places <- tribble(
  ~name,          ~lat,     ~lon,
  "Cardiff",      51.4816, -3.1791,
  "Swansea",      51.6214, -3.9436,
  "Newport",      51.5842, -2.9977,
  "Wrexham",      53.0466, -2.9925,
  "Bangor",       53.2274, -4.1293,
  "Aberystwyth",  52.4153, -4.0829
) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_transform(27700)
places <- bind_cols(places, as_tibble(st_coordinates(places)))

# ---- Figure 1: distribution of the simulated outcome -----------------------
hist_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    panel.grid.minor = element_blank()
  )

# A few very large values squeeze the plot, so the axis stops at the 99.5th percentile
minutes_cut <- quantile(active_travel$active_minutes, 0.995)

minutes_hist <- ggplot(filter(active_travel, active_minutes <= minutes_cut), aes(active_minutes)) +
  geom_histogram(bins = 60, fill = "#3b7ea1", colour = "white", linewidth = 0.1) +
  scale_x_continuous(labels = label_comma()) +
  scale_y_continuous(labels = label_comma()) +
  labs(title = "Minutes per week", x = "Weekly minutes of active travel", y = "Respondents") +
  hist_theme

log_hist <- ggplot(active_travel, aes(log_active_minutes)) +
  geom_histogram(bins = 40, fill = "#3b7ea1", colour = "white", linewidth = 0.1) +
  scale_y_continuous(labels = label_comma()) +
  labs(title = "Log minutes per week", x = "Log weekly minutes of active travel", y = "Respondents") +
  hist_theme

fig_outcome <- minutes_hist + log_hist

save_figure(fig_outcome, "fig_outcome_distribution", width = 10, height = 3.6)

# ---- Figure 2: area-level auxiliary data with reference places --------------
map_theme <- theme_void(base_size = 12) +
  theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    legend.position = "bottom",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

bar_guide <- guide_colourbar(
  title.position = "top",
  title.hjust = 0.5,
  barwidth = grid::unit(5, "cm"),
  barheight = grid::unit(0.3, "cm"),
  raster = FALSE  # draw the colour bar as vector shapes (keeps EPS fully vector)
)

# ggplot2 >= 3.5 names the scale transformation `transform`; older versions `trans`
viridis_scale <- function(transform, ...) {
  if (packageVersion("ggplot2") >= "3.5.0") {
    scale_fill_viridis_c(transform = transform, ...)
  } else {
    scale_fill_viridis_c(trans = transform, ...)
  }
}

aux_map <- function(variable, title, legend_title, labels = waiver(),
                    transform = "identity", breaks = waiver(),
                    label_size = 3, guide = bar_guide) {
  # Colour scale spans the 2nd-98th percentile so that differences between
  # most MSOAs are visible; the few extreme MSOAs take the end colours
  limits <- quantile(msoa_boundaries[[variable]], c(0.02, 0.98), na.rm = TRUE)
  ggplot(msoa_boundaries) +
    geom_sf(aes(fill = .data[[variable]]), colour = "transparent") +
    geom_point(data = places, aes(X, Y), size = 1.6, colour = "black",
               fill = "white", shape = 21, stroke = 0.6) +
    geom_label_repel(
      data = places, aes(X, Y, label = name),
      size = label_size, label.size = 0, fill = "white",  # solid: EPS cannot store transparency
      label.padding = unit(0.12, "lines"), min.segment.length = 0,
      segment.colour = "grey30", segment.size = 0.3,
      box.padding = 0.4, seed = 1
    ) +
    viridis_scale(
      option = "magma", direction = -1,
      transform = transform, breaks = breaks, labels = labels,
      limits = limits, oob = squish,
      name = legend_title, guide = guide
    ) +
    labs(title = title) +
    coord_sf(datum = NA) +
    map_theme
}

fig_aux <- wrap_plots(
  aux_map("pop_density", "Population density", "Residents per sq. km (log scale)",
          labels = label_comma(), transform = "log10",
          breaks = c(10, 100, 1000, 10000)),
  aux_map("age_adult_mean", "Mean adult age", "Years",
          labels = label_number(accuracy = 1)),
  aux_map("caraccess_adult_share", "Adults with car access", "Share of adults",
          labels = label_percent(accuracy = 1)),
  aux_map("female_adult_share", "Female adults", "Share of adults",
          labels = label_percent(accuracy = 1)),
  ncol = 2
) &
  theme(plot.margin = margin(5, 5, 25, 5))

save_figure(fig_aux, "fig_aux_descriptives", width = 10, height = 13)

# ---- Figure 3: combined data overview (checks-style layout) ---------------
#  Top row: outcome histograms in grey; bottom row: the four area-level maps
grey_hist <- function(variable, title, x_title, bins, data = active_travel) {
  ggplot(data, aes(.data[[variable]])) +
    geom_histogram(bins = bins, fill = "grey55", colour = "white", linewidth = 0.1) +
    scale_y_continuous(labels = label_comma()) +
    labs(title = title, x = x_title, y = "Respondents") +
    hist_theme
}

g1 <- grey_hist("active_minutes", "Minutes per week", "Weekly minutes of active travel",
                bins = 60, data = filter(active_travel, active_minutes <= minutes_cut)) +
  scale_x_continuous(labels = label_comma())
g2 <- grey_hist("log_active_minutes", "Log minutes per week",
                "Log weekly minutes of active travel", bins = 40)

small_guide <- guide_colourbar(
  title.position = "top",
  title.hjust = 0.5,
  barwidth = grid::unit(3.2, "cm"),
  barheight = grid::unit(0.25, "cm"),
  raster = FALSE
)

g3 <- aux_map("pop_density", "Population density", "Residents per sq. km (log)",
              labels = label_comma(), transform = "log10",
              breaks = c(10, 100, 1000, 10000), label_size = 2.3, guide = small_guide)
g4 <- aux_map("age_adult_mean", "Mean adult age", "Years",
              labels = label_number(accuracy = 1), label_size = 2.3, guide = small_guide)
g5 <- aux_map("caraccess_adult_share", "Adults with car access", "Share of adults",
              labels = label_percent(accuracy = 1), breaks = c(0.7, 0.8, 0.9),
              label_size = 2.3, guide = small_guide)
g6 <- aux_map("female_adult_share", "Female adults", "Share of adults",
              labels = label_percent(accuracy = 1), label_size = 2.3, guide = small_guide)

fig_overview <- (g1 | g2) / (g3 | g4 | g5 | g6) + plot_layout(heights = c(1, 1.6))

save_figure(fig_overview, "fig_data_overview", width = 13, height = 8.5)

cat("Figures written to", normalizePath(out_dir), "\n")
