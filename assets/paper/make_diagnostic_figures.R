# =====================================================================
#  Paper figures from the cross-method comparison (diagnostics.qmd)
# =====================================================================
#  Run from the project root: Rscript assets/paper/make_diagnostic_figures.R
#  Run after rendering all four method workbooks.
#  Writes to assets/paper/outputs/ as PDF (for LaTeX) and EPS (for submission):
#    fig_maps      true values and estimates (top) and relative errors
#                  (bottom), for the most recent wave
#    fig_bysample  RMSE and coverage of 95% intervals by the number of
#                  respondents in each MSOA-wave
# =====================================================================

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(sf)
library(ggplot2)
library(patchwork)
library(scales)

base_path <- here::here("data")
output_path <- here::here("outputs")
out_dir <- here::here("assets", "paper", "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
selected_time_id <- 2025
variance_tolerance <- 1e-8

method_labels <- c(
  "Truth" = "True values",
  "Direct" = "Direct",
  "FH" = "Area-level SAE",
  "BHF" = "Unit-level SAE\nwith area summaries",
  "MRP Rich" = "Unit-level SAE\nwith poststratification"
)
method_levels <- setdiff(names(method_labels), "Truth")
method_colours <- c(
  "Direct" = "#7f7f7f",
  "FH" = "#2F6F9F",
  "BHF" = "#4d9221",
  "MRP Rich" = "#D95F02"
)

# Save one figure as PDF and EPS (EPS through cairo, so fonts are embedded)
save_figure <- function(plot, name, width, height) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), plot, width = width, height = height)
  ggsave(file.path(out_dir, paste0(name, ".eps")), plot, width = width, height = height,
         device = cairo_ps, fallback_resolution = 600)
}

# ---- Data: estimates of each method joined to the true values --------------
truth <- read_csv(file.path(base_path, "clean", "truth_area_time.csv"),
                  show_col_types = FALSE) |>
  select(area_id, time_id, true_mean_log)

direct_file <- read_csv(file.path(output_path, "activetravel_estimates_direct.csv"),
                        show_col_types = FALSE)

read_model <- function(file, method, prefix) {
  read_csv(file.path(output_path, file), show_col_types = FALSE) |>
    transmute(
      method = method, area_id, time_id,
      estimate = .data[[paste0(prefix, "_estimate")]],
      lower = .data[[paste0(prefix, "_lower")]],
      upper = .data[[paste0(prefix, "_upper")]]
    )
}

evaluation <- bind_rows(
  direct_file |>
    transmute(
      method = "Direct", area_id, time_id,
      estimate = direct_estimate,
      ok = is.finite(variance) & variance > variance_tolerance,
      lower = if_else(ok, estimate - qnorm(0.975) * sqrt(variance), NA_real_),
      upper = if_else(ok, estimate + qnorm(0.975) * sqrt(variance), NA_real_)
    ) |>
    select(-ok),
  read_model("activetravel_estimates_fh.csv", "FH", "fh"),
  read_model("activetravel_estimates_bhf.csv", "BHF", "bhf"),
  read_model("activetravel_estimates_mrp_rich.csv", "MRP Rich", "mrp")
) |>
  left_join(direct_file |> select(area_id, time_id, n), by = c("area_id", "time_id")) |>
  left_join(truth, by = c("area_id", "time_id")) |>
  mutate(
    method = factor(method, levels = method_levels),
    n = replace_na(n, 0L),
    sample_band = cut(n, breaks = c(-Inf, 0, 4, 9, Inf),
                      labels = c("0", "1-4", "5-9", "10+")),
    error = estimate - true_mean_log,
    covered = true_mean_log >= lower & true_mean_log <= upper
  )

msoa_boundaries <- st_read(file.path(base_path, "boundaries-msoa.geojson"), quiet = TRUE) |>
  rename(area_id = MSOA21CD) |>
  filter(str_starts(area_id, "W")) |>
  st_transform(27700) |>
  select(area_id)

# ---- Figure: maps of true values, estimates and errors ---------------------
map_theme <- theme_void(base_size = 11) +
  theme(
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    legend.position = "bottom",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

bar_guide <- guide_colourbar(
  title.position = "top", title.hjust = 0.5,
  barwidth = grid::unit(6, "cm"), barheight = grid::unit(0.3, "cm"),
  raster = FALSE  # vector colour bar, so the EPS stays fully vector
)

wave <- function(data) filter(data, time_id == selected_time_id)
truth_range <- exp(range(wave(truth)$true_mean_log))
error_limit <- 50

estimate_scale <- scale_fill_viridis_c(
  option = "magma", direction = -1,  # light = low, as in fig_data_overview
  limits = truth_range, oob = squish,
  labels = label_number(accuracy = 1), na.value = "grey85",
  name = "Minutes per week (geometric mean)", guide = bar_guide
)
error_scale <- scale_fill_gradient2(
  low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
  limits = c(-error_limit, error_limit), oob = squish,
  labels = label_number(accuracy = 1, suffix = "%"), na.value = "grey85",
  name = paste0("Error relative to the true value (beyond \u00b1", error_limit, "% at the ends)"),
  guide = bar_guide
)

one_map <- function(values, title, fill_scale) {
  msoa_boundaries |>
    left_join(values, by = "area_id") |>
    ggplot() +
    geom_sf(aes(fill = value), colour = "transparent") +
    fill_scale +
    labs(title = title) +
    coord_sf(datum = NA) +
    map_theme
}

estimate_maps <- c(
  list(one_map(wave(truth) |> transmute(area_id, value = exp(true_mean_log)),
               method_labels[["Truth"]], estimate_scale)),
  lapply(method_levels, \(m) one_map(
    wave(evaluation) |> filter(method == m) |> transmute(area_id, value = exp(estimate)),
    method_labels[[m]], estimate_scale
  ))
)

error_maps <- c(
  list(plot_spacer()),  # no error for the true values
  lapply(method_levels, \(m) one_map(
    wave(evaluation) |> filter(method == m) |> transmute(area_id, value = 100 * (exp(error) - 1)),
    NULL, error_scale
  ))
)

fig_maps <- (wrap_plots(estimate_maps, nrow = 1) + plot_layout(guides = "collect")) /
  (wrap_plots(error_maps, nrow = 1) + plot_layout(guides = "collect")) &
  theme(legend.position = "bottom")

save_figure(fig_maps, "fig_maps", width = 16, height = 9.5)

# ---- Figure: accuracy by sample size ----------------------------------------
accuracy_by_band <- evaluation |>
  group_by(method, sample_band) |>
  summarise(
    cells = sum(is.finite(estimate)),
    rmse = sqrt(mean(error^2, na.rm = TRUE)),
    coverage = 100 * mean(covered, na.rm = TRUE),
    .groups = "drop"
  ) |>
  filter(cells > 0)

line_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

colour_scale <- scale_colour_manual(
  values = method_colours,
  labels = str_replace(method_labels[method_levels], "\n", " "),
  name = NULL
)

rmse_panel <- ggplot(accuracy_by_band, aes(sample_band, rmse, colour = method, group = method)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.8) +
  colour_scale +
  scale_y_continuous(limits = c(0, NA)) +
  labs(title = "RMSE", x = "Respondents in the MSOA-wave", y = "RMSE (log scale)") +
  line_theme

coverage_panel <- accuracy_by_band |>
  filter(is.finite(coverage)) |>
  ggplot(aes(sample_band, coverage, colour = method, group = method)) +
  geom_hline(yintercept = 95, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1) +
  geom_point(size = 2.8) +
  colour_scale +
  scale_y_continuous(limits = c(NA, 100)) +
  labs(title = "Coverage of 95% intervals", x = "Respondents in the MSOA-wave",
       y = "Coverage (%)") +
  line_theme

fig_bysample <- (rmse_panel | coverage_panel) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_figure(fig_bysample, "fig_bysample", width = 12, height = 5)

cat("Figures written to", normalizePath(out_dir), "\n")

