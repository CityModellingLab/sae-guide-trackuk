# =====================================================================
#  Accuracy table for the paper (LaTeX)
# =====================================================================
#  Run from the project root: Rscript assets/paper/make_accuracy_table.R
#  Run after rendering all four method workbooks. Reads the exported
#  estimates and the true values, and writes assets/paper/outputs/accuracy_table.tex
#  (requires \usepackage{booktabs}).
#
#  Measures (log-minutes scale, MSOA-years with at least one respondent,
#  so that all four methods are compared on the same cells):
#    Bias, RMSE, typical error (%), coverage of 95% intervals, mean
#    interval width, Spearman rank correlation and the share of the true
#    bottom-quintile MSOAs identified (both averaged over the three waves).
# =====================================================================

library(dplyr)
library(readr)
library(tidyr)

base_path <- here::here("data")
output_path <- here::here("outputs")
out_dir <- here::here("assets", "paper", "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, "accuracy_table.tex")

truth <- read_csv(file.path(base_path, "clean", "truth_area_time.csv"),
                  show_col_types = FALSE) |>
  select(area_id, time_id, true_mean_log)

direct <- read_csv(file.path(output_path, "activetravel_estimates_direct.csv"),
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
  direct |>
    transmute(
      method = "Direct", area_id, time_id,
      estimate = direct_estimate,
      ok = is.finite(variance) & variance > 1e-8,
      lower = if_else(ok, estimate - qnorm(0.975) * sqrt(variance), NA_real_),
      upper = if_else(ok, estimate + qnorm(0.975) * sqrt(variance), NA_real_)
    ) |>
    select(-ok),
  read_model("activetravel_estimates_fh.csv", "Area-level (FH)", "fh"),
  read_model("activetravel_estimates_bhf.csv", "Unit-level, summaries", "bhf"),
  read_model("activetravel_estimates_mrp_rich.csv", "Unit-level, MRP", "mrp")
) |>
  left_join(direct |> select(area_id, time_id, n), by = c("area_id", "time_id")) |>
  left_join(truth, by = c("area_id", "time_id")) |>
  filter(n > 0) |>
  mutate(
    method = factor(method, levels = unique(method)),
    error = estimate - true_mean_log
  )

accuracy <- evaluation |>
  group_by(method) |>
  summarise(
    bias = mean(error, na.rm = TRUE),
    rmse = sqrt(mean(error^2, na.rm = TRUE)),
    coverage = 100 * mean(true_mean_log >= lower & true_mean_log <= upper, na.rm = TRUE),
    width = mean(upper - lower, na.rm = TRUE),
    .groups = "drop"
  )

ranking <- evaluation |>
  filter(is.finite(estimate)) |>
  group_by(method, time_id) |>
  mutate(tq = ntile(true_mean_log, 5), eq = ntile(estimate, 5)) |>
  summarise(
    rho = cor(estimate, true_mean_log, method = "spearman"),
    bottom = 100 * mean(eq[tq == 1] == 1),
    .groups = "drop_last"
  ) |>
  summarise(rho = mean(rho), bottom = mean(bottom), .groups = "drop")

tab <- left_join(accuracy, ranking, by = "method")
n_cells <- n_distinct(paste(evaluation$area_id, evaluation$time_id))

f <- function(x, d) formatC(x, format = "f", digits = d)
rows <- with(tab, sprintf(
  "%s & %s & %s (%s) & %s & %s & %s & %s \\\\",
  as.character(method), f(bias, 3), f(rmse, 3), f(100 * (exp(rmse) - 1), 0),
  f(coverage, 1), f(width, 2), f(rho, 2), f(bottom, 0)
))

writeLines(c(
  "% Requires \\usepackage{booktabs}",
  "\\begin{table}[htbp]",
  "\\centering",
  "\\footnotesize",
  "\\setlength{\\tabcolsep}{4pt}",
  "\\caption{Accuracy of the direct and model-based estimates against the true values.}",
  "\\label{tab:accuracy}",
  "\\begin{tabular}{lcccccc}",
  "\\toprule",
  " & & & \\multicolumn{2}{c}{95\\% intervals} & \\multicolumn{2}{c}{Ranking} \\\\",
  "\\cmidrule(lr){4-5} \\cmidrule(lr){6-7}",
  "Method & Bias & RMSE (\\%) & Coverage & Width & Rank corr. & Bottom 20\\% \\\\",
  "\\midrule",
  rows,
  "\\bottomrule",
  "\\end{tabular}",
  "\\par\\smallskip",
  "\\begin{minipage}{0.95\\linewidth}\\footnotesize",
  paste0(
    "\\textit{Notes:} All measures are computed on the log-minutes scale for the ",
    format(n_cells, big.mark = ","),
    " MSOA-waves with at least one respondent, so that the four methods are compared on the same cells. ",
    "RMSE: root mean squared error; the value in brackets is the corresponding typical relative error in minutes per week. ",
    "Coverage: percentage of 95\\% intervals (confidence intervals for direct estimates, credible intervals otherwise) containing the true value; ",
    "direct intervals are undefined where the sampling variance is zero. ",
    "Width: mean interval width on the log scale. Rank corr.: Spearman correlation between estimated and true values; Bottom 20\\%: percentage of the MSOAs in the true lowest quintile ",
    "that each method also places in its lowest quintile. Ranking measures are averaged over the three waves."
  ),
  "\\end{minipage}",
  "\\end{table}"
), out_file)

cat("Written", out_file, "\n")
print(tab, width = Inf)
