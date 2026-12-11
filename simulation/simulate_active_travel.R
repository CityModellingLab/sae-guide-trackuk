# =====================================================================
#  Simulate "weekly minutes of active travel" for the SAE tutorial
#  Run from the project root: Rscript simulation/simulate_active_travel.R
# =====================================================================
#  Active travel = walking or cycling to get somewhere (work, shops,
#  school), not for leisure. Synthetic outcome on REAL structure:
#  same respondents, MSOAs, periods, covariates, weights, population.
#
#  Data-generating model (log scale):
#    log(minutes_i) = b0 + age[band_i] + sex[i] + nocar[i]
#                     + area[msoa_i] + time[period_i] + e_i
#    area  = density effect + BYM2-type field (ICAR + iid) on MSOA map
#    e_i   ~ Normal(0, sigma_e^2)
#
#  Inputs: simulation/sim_input/ (starting.csv, pop.csv and boundaries)
#  Outputs (folder "simulation/sim_output"):
#    data_active_travel.csv    original data + age_band, active_minutes,
#                              log_active_minutes
#    truth_area_time.csv       true MSOA x period values (population)
#    true_parameters.csv       every value used to generate the data
#    adjacency_edges.csv       neighbour list incl. Anglesey links
#    checks.png                distribution, maps and recovery checks
# =====================================================================

suppressPackageStartupMessages({
  library(sf); library(spdep); library(ggplot2); library(patchwork)
})

## ---- CONFIG -------------------------------------------------------------
simulation_dir <- here::here("simulation")
sample_path   <- file.path(simulation_dir, "sim_input", "starting.csv")
pop_path      <- file.path(simulation_dir, "sim_input", "pop.csv")
boundary_path <- file.path(simulation_dir, "sim_input", "boundaries-msoa.geojson")
out_dir       <- file.path(simulation_dir, "sim_output")
seed          <- 20261125

# True parameters (log scale; exp(b) - 1 = % difference in minutes)
b0        <- log(55)    # ref: female, 35_49, has car, 2021, average area
b_age     <- c("16_24" = 0.22, "25_34" = 0.10, "35_49" = 0,
               "50_64" = -0.08, "65_plus" = -0.40)
b_male    <- 0.07       # men ~ +7%
b_nocar   <- log(1.8)   # no car ~ +80%
b_time    <- c("2021" = 0, "2023" = 0.05, "2025" = 0.10)
b_density <- 0.12       # per SD of log population density (urban > rural)
sigma_u   <- 0.18       # SD of BYM2 area field
rho       <- 0.7        # share of area field that is spatially structured
sigma_e   <- 0.85       # individual SD
cap_min   <- 1260       # cap: 3 hours a day (only trims extreme draws)
anglesey_link_m <- 500  # link Anglesey-Gwynedd MSOAs closer than this
## ------------------------------------------------------------------------

set.seed(seed)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
age_levels <- names(b_age)

## ---- 1. Data ------------------------------------------------------------
s <- read.csv(sample_path, check.names = FALSE)
s <- s[, c("unit_id", "time_id", "area_id", "strata", "weight",
           "sex", "age", "caraccess")]
p <- read.csv(pop_path, check.names = FALSE)

# Ages are not whole numbers (e.g. 24.4 = aged 24), so bands are closed on the
# left: [16, 25) = 16_24, [25, 35) = 25_34, ... (as Census age bands)
s$age_band <- as.character(cut(s$age, c(-Inf, 25, 35, 50, 65, Inf),
                               labels = age_levels, right = FALSE))
s$sex_label <- c("1" = "Male", "2" = "Female")[as.character(s$sex)]

## ---- 2. Map, neighbours and Anglesey links -------------------------------
b <- st_read(boundary_path, quiet = TRUE)
b <- b[substr(b$MSOA21CD, 1, 1) == "W", c("MSOA21CD", "MSOA21NM")]
b <- st_make_valid(st_transform(b, 27700))
b <- b[order(b$MSOA21CD), ]
codes <- b$MSOA21CD
n_area <- length(codes)

nb <- poly2nb(b, queen = TRUE)
ang <- which(grepl("^Isle of Anglesey", b$MSOA21NM))
gwy <- which(grepl("^Gwynedd", b$MSOA21NM))
d <- st_distance(b[ang, ], b[gwy, ])
units(d) <- NULL
pairs <- which(d < anglesey_link_m, arr.ind = TRUE)
if (nrow(pairs) == 0) pairs <- which(d == min(d), arr.ind = TRUE)
links <- data.frame(from = ang[pairs[, 1]], to = gwy[pairs[, 2]])
for (k in seq_len(nrow(links))) {
  i <- links$from[k]; j <- links$to[k]
  nb[[i]] <- sort(unique(c(setdiff(nb[[i]], 0L), j)))
  nb[[j]] <- sort(unique(c(setdiff(nb[[j]], 0L), i)))
}
stopifnot(n.comp.nb(nb)$nc == 1)
links$from_name <- b$MSOA21NM[links$from]
links$to_name   <- b$MSOA21NM[links$to]

## ---- 3. True area effects -------------------------------------------------
# (a) urbanity: log population density (people per km2)
pop_area <- tapply(p$pop_count[p$time_id == min(p$time_id)],
                   p$area_id[p$time_id == min(p$time_id)], sum)[codes]
km2 <- as.numeric(st_area(b)) / 1e6
z_dens <- as.numeric(scale(log(pop_area / km2)))

# (b) ICAR field, scaled so its typical marginal variance is 1 (BYM2)
W <- nb2mat(nb, style = "B", zero.policy = TRUE)
Q <- diag(rowSums(W)) - W
eq <- eigen(Q, symmetric = TRUE)
keep <- seq_len(n_area - 1)                 # drop the zero eigenvalue
Qinv <- eq$vectors[, keep] %*% (t(eq$vectors[, keep]) / eq$values[keep])
scale_icar <- exp(mean(log(diag(Qinv))))
phi <- as.numeric(eq$vectors[, keep] %*% (rnorm(length(keep)) /
                                            sqrt(eq$values[keep])))
phi <- phi / sqrt(scale_icar)
v <- rnorm(n_area)

area_eff <- b_density * z_dens + sigma_u * (sqrt(rho) * phi + sqrt(1 - rho) * v)
area_eff <- area_eff - mean(area_eff)
names(area_eff) <- codes

## ---- 4. Simulate individuals ---------------------------------------------
# Rows with missing sex/car access: a value is drawn ONLY to generate the
# outcome; the covariate itself stays missing in the output.
fill <- function(x) {
  m <- is.na(x)
  if (any(m)) x[m] <- sample(x[!m], sum(m), replace = TRUE)
  x
}
sex_gen <- fill(s$sex_label)
car_gen <- fill(s$caraccess)

eta <- b0 + b_age[s$age_band] + b_male * (sex_gen == "Male") +
  b_nocar * (car_gen == 0) + area_eff[s$area_id] +
  b_time[as.character(s$time_id)]
raw_min <- exp(eta + rnorm(nrow(s), 0, sigma_e))
n_capped <- sum(raw_min > cap_min)
s$active_minutes <- pmin(pmax(round(raw_min), 1), cap_min)
s$log_active_minutes <- log(s$active_minutes)

out <- s[, setdiff(names(s), "sex_label")]
write.csv(out, file.path(out_dir, "data_active_travel.csv"), row.names = FALSE)

## ---- 5. Truth for every MSOA x period (population level) -----------------
p$eta <- b0 + b_age[p$age_band] + b_male * (p$sex == "Male") +
  b_nocar * (p$caraccess == 0) + area_eff[p$area_id] +
  b_time[as.character(p$time_id)]
truth <- do.call(rbind, lapply(split(p, list(p$area_id, p$time_id)), function(g) {
  data.frame(area_id = g$area_id[1], msoa_name = g$msoa_name[1],
             time_id = g$time_id[1], pop = sum(g$pop_count),
             true_mean_log = sum(g$pop_count * g$eta) / sum(g$pop_count),
             true_mean_minutes = sum(g$pop_count * exp(g$eta + sigma_e^2 / 2)) /
               sum(g$pop_count))
}))
truth$true_geo_mean_minutes <- exp(truth$true_mean_log)
truth$true_area_effect <- area_eff[truth$area_id]
truth <- truth[order(truth$area_id, truth$time_id), ]
rownames(truth) <- NULL
write.csv(truth, file.path(out_dir, "truth_area_time.csv"), row.names = FALSE)

## ---- 6. Parameters and neighbours -----------------------------------------
pars <- data.frame(
  parameter = c("b0 (log)", paste0("age_", names(b_age)), "male", "no_car",
                paste0("time_", names(b_time)), "density_per_SD",
                "sigma_u (BYM2)", "rho (BYM2)", "sigma_e", "cap_minutes",
                "seed", "anglesey_links"),
  value = c(b0, b_age, b_male, b_nocar, b_time, b_density, sigma_u, rho,
            sigma_e, cap_min, seed, nrow(links)))
write.csv(pars, file.path(out_dir, "true_parameters.csv"), row.names = FALSE)

edges <- do.call(rbind, lapply(seq_along(nb), function(i)
  data.frame(from = codes[i], to = codes[nb[[i]]])))
write.csv(edges, file.path(out_dir, "adjacency_edges.csv"), row.names = FALSE)
saveRDS(nb, file.path(out_dir, "nb_with_anglesey_links.rds"))

## ---- 7. Checks -------------------------------------------------------------
cat("\nAnglesey links added:\n"); print(links[, c("from_name", "to_name")])
cat("\nMinutes per week:\n"); print(summary(s$active_minutes))
print(quantile(s$active_minutes, c(.05, .1, .25, .5, .75, .9, .95, .99)))
cat("Draws capped at", cap_min, ":", n_capped, "\n")

cat("\nRecovery check (simple regression, no area effects):\n")
cc <- s[!is.na(s$sex) & !is.na(s$caraccess), ]
cc$age_band <- factor(cc$age_band, levels = c("35_49", setdiff(age_levels, "35_49")))
fit <- lm(log_active_minutes ~ age_band + I(sex == 1) + I(caraccess == 0) +
            factor(time_id), data = cc)
print(round(cbind(estimate = coef(fit)[-1],
                  true = c(b_age[levels(cc$age_band)[-1]], b_male, b_nocar,
                           b_time[-1])), 3))

# direct (weighted) estimates of mean log-minutes per MSOA x period
dir_est <- aggregate(cbind(wy = weight * log_active_minutes, w = weight) ~
                       area_id + time_id, data = s, FUN = sum)
dir_est$direct <- dir_est$wy / dir_est$w
cmp <- merge(dir_est, truth, by = c("area_id", "time_id"))
cat("\nCorrelation direct vs truth (mean log-minutes):",
    round(cor(cmp$direct, cmp$true_mean_log), 2), "\n")
icc <- var(area_eff) / (var(area_eff) + sigma_e^2)
cat("Share of variance between areas (ICC):", round(icc, 3), "\n")

# figures
map_t <- merge(b, truth[truth$time_id == 2025, ], by.x = "MSOA21CD", by.y = "area_id")
map_d <- merge(b, cmp[cmp$time_id == 2025, c("area_id", "direct")],
               by.x = "MSOA21CD", by.y = "area_id", all.x = TRUE)
lims <- range(exp(map_t$true_mean_log))   # direct values outside are squished
fill_sc <- scale_fill_viridis_c(limits = lims, oob = scales::squish,
                                name = "min/week", na.value = "grey85")
g1 <- ggplot(s, aes(active_minutes)) + geom_histogram(bins = 60) +
  labs(title = "Minutes per week", x = NULL, y = NULL) + theme_minimal()
g2 <- ggplot(s, aes(log_active_minutes)) + geom_histogram(bins = 60) +
  labs(title = "log(minutes)", x = NULL, y = NULL) + theme_minimal()
g3 <- ggplot(map_t) + geom_sf(aes(fill = exp(true_mean_log)), colour = NA) +
  fill_sc + labs(title = "True geometric mean, 2025") + theme_void()
g4 <- ggplot(map_d) + geom_sf(aes(fill = exp(direct)), colour = NA) +
  fill_sc + labs(title = "Direct estimate, 2025") + theme_void()
g5 <- ggplot(cmp, aes(true_mean_log, direct)) + geom_point(alpha = .3) +
  geom_abline(colour = "red") +
  labs(title = "Direct vs truth (log scale)", x = "truth", y = "direct") +
  theme_minimal()
ggsave(file.path(out_dir, "checks.png"),
       (g1 | g2) / (g3 | g4 | g5) + plot_layout(heights = c(1, 1.4)),
       width = 13, height = 8.5, dpi = 130, bg = "white")
cat("\nDone. Files in", out_dir, "\n")
