#' ---
#' title: "3. Shift Indicators"
#' execute:
#'   echo: true      # code shown, collapsed (code-fold in _quarto.yml)
#'   warning: false  # hide warnings
#'   message: false  # hide messages
#' ---

#+
#| label: setup
#| include: false
knitr::opts_chunk$set(results = "hide", autodep = TRUE)
# Update sdmTMB and dshift if GitHub has newer versions (quick if nothing
# changed). sdmTMB needs the project-type-response branch until it's merged.
pak::pak(c(
  "sdmTMB/sdmTMB@project-type-response",
  "pbs-assess/sdmTMB-DSAF-workflow/dshift"
), ask = FALSE)

library(dplyr)
library(sdmTMB)
library(dshift)
library(ggplot2)
library(sf)
library(patchwork)
library(broom)
library(kableExtra)

source(here::here("R", "00-settings.R"))
source(here::here("R", "functions.R"))

# Set for your model ----------------------------------------------------------
# Model inputs. Projection settings are set where they're used, each marked
# "Set for your model" (forecast horizon, prediction grid factors and scaling,
# cached draws, nsim).
model_name <- "dogfish-dgg-rw" # fit file in fit_dir, without .rds
grid_file <- "syn-wcvi-grid.rds" # in data_gen_dir, from demo-00-get-survey-grid.R
region_colours <- c("WCVI N" = "#0072B2", "WCVI S" = "#D55E00") # named by the grid's `region` values (excludes "all")

#' ## Model and prediction grid {#inputs}
#'
#' Load the fitted model and build the prediction grid passed to `project()`.

#+
#| label: load-model-outputs
fit_path <- file.path(fit_dir, paste0(model_name, ".rds"))
fit <- readRDS(fit_path)
fit

fit$data |> glimpse()
unique(fit$data$year)

last_historical_year <- max(fit$data$year) # use for centring so no ambiguity in lm trend intercept

grid_covariates <- readRDS(file.path(model_input_dir, "grid-covariates.rds"))
# check_data_sources(fit = fit, grid_covariates = grid_covariates)
grid <- readRDS(file.path(data_gen_dir, grid_file))

# Unmatched regions would otherwise plot silently in grey
missing_colours <- setdiff(unique(grid$region), names(region_colours))
if (length(missing_colours) > 0) {
  cli::cli_abort("{.var region_colours} has no colour for region{?s} {.val {missing_colours}}.")
}

forecast_end_year <- 2040 # Set for your model: maximum projection horizon (if covariate data available)

# grid is cell x region; grid_covariates is cell x year, extracted once per
# whole cell, so both halves of a split cell share covariates but keep their own
# `area` (hence many-to-many). Covariates are scaled with the fit's means/SDs
# (see 02), and rows are dropped only where a covariate the model uses is
# missing.
prediction_grid <- grid |>
  sf::st_drop_geometry() |>
  left_join(grid_covariates, by = c("cell", "X", "Y"), relationship = "many-to-many") |>
  filter(year >= min(fit$data$year), year <= forecast_end_year) |>
  mutate(
    # Set for your model: one line per factor and scaled covariate in the formula.
    # Non-spatial factors: same pattern and levels as the predict chunk in 02
    # (survey_abbrev is only an example). A season level should match
    # predict_month (01).
    survey_abbrev = factor("SYN WCVI", levels = levels(fit$data$survey_abbrev)),
    log_depth_scaled = (log_depth - mean(fit$data$log_depth)) / sd(fit$data$log_depth),
    bottom_temp_scaled = (bottom_temp - mean(fit$data$bottom_temp)) / sd(fit$data$bottom_temp)
  ) |>
  tidyr::drop_na(any_of(unlist(purrr::map(fit$formula, all.vars))))

# Years with a missing covariate are dropped above, so a covariate product that
# ends early (e.g. a reanalysis rather than a projection) truncates the forecast
if (max(prediction_grid$year) < forecast_end_year) {
  cli::cli_warn("Covariates end in {max(prediction_grid$year)}; projections stop there, not at {.code forecast_end_year} = {forecast_end_year}.")
}

# Fail here, not after project(): one row per cell x region x year, and the
# same total area every year
# Note: not implemented in dshift version 0.0.0.9002; will add after checks
# check_prediction_grid(prediction_grid, last_historical_year = last_historical_year)

# Region outlines for map overlays, dissolved from the grid so they follow the
# grid's edge (not the full management-unit boundary). Indicators use the
# `region` key already in the grid.
region_polys <- grid |>
  group_by(region) |>
  summarise(.groups = "drop")
region_layer <- geom_sf(data = region_polys, fill = NA, linewidth = 0.5)

#' The grid is one set of cells held in two tables, joined by key. Only `grid`
#' has geometry; everything else is a plain data.frame joined back to it for maps.
#'
#' | object            | what it is                                                   | made by                    | key                    |
#' |-------------------|--------------------------------------------------------------|----------------------------|------------------------|
#' | `grid`            | cell geometry: `cell`, `region`, `X`, `Y`, `area`, `geometry` (sf) | `demo-00-get-survey-grid.R` | `cell` x `region`      |
#' | `grid_covariates` | raw covariates: `X`, `Y`, `depth_m`, `log_depth`, `bottom_temp` | `01-data-prep.R`           | `cell` x `year`        |
#' | `prediction_grid` | `newdata` for `predict()`/`project()`: the two joined, years filtered, covariates scaled with the fit's means/SDs | here (and 02 for the fitted years) | `cell` x `region` x `year` |
#'
#' * A cell straddling a region boundary has one row per region in `grid`, each
#' with its own `area` (used to weight the indicators), sharing the parent `cell`
#' id and one `X`/`Y` (the centroid of the whole cell). Its covariates are
#' extracted once at that centroid, so `grid_covariates` is keyed by `cell` only.
#'
#' * `prediction_grid` is built here, not in 01, because it depends on the model:
#' the year range, the scaling, which covariates must be non-missing, and the
#' reference level of any factor (e.g. `survey_abbrev`, season). Factors held at
#' one reference level keep the grid one row per `cell` x `region` x `year`. If
#' season (for example) is only an intercept, the choice doesn't change the
#' distribution-shape indicators (only total abundance and area efficiency
#' scale). If season has its own spatial field (SVC) or interacts with other
#' covariates, the chosen season is the distribution being described.
#' To report each season instead, keep one row per season and add `season` to `by`
#' in the indicator functions; `check_prediction_grid()` (not yet in dshift) will stop on repeated rows otherwise.
#'
#' * The grid can be historical-only (no years after the last fitted year); see
#' [Simulated draws](#sim-draws) below.
#'
#' * `fit` should be refittable from the inputs: `sdmTMB` objects saved under an
#' older `sdmTMB` version can fail to reload. The script assumes the model was not
#' fit with forecast years; projections are done here with `project()`.

#+
#| results: markup
head(prediction_grid)

#' **`region_polys` — sf object, one row per region**

#+
#| results: markup
region_polys

#' Region outlines dissolved from `grid` (`group_by(region) |>
#' summarise()`), used only for map overlays (`region_layer`), not for per-cell
#' joins: indicators use the `region` key already in the grid. Because they come
#' from the grid, they trace the grid's edge rather than the full management-unit
#' boundary (e.g. a NAFO division extending onto land or past the survey
#' footprint), and there is no separate shapefile to keep in sync. The regions
#' themselves are assigned in the grid script (`demo-00-get-survey-grid.R`); in
#' the dogfish demo they are two toy N/S rectangles splitting the WCVI grid
#' (`R/make-wcvi-region-polygons.R`).
#'
#' | column     | type       | notes                                                   |
#' |------------|------------|---------------------------------------------------------|
#' | `region`   | chr        | `region` values in the grid (e.g. `"3Ps"`)              |
#' | `geometry` | POLYGON sf | dissolved grid cells, grid CRS                          |
#'
#' ## Simulated draws {#sim-draws}

#+
#| label: questions
#| echo: false
# Predictions conditioned on best estimate of random effects
# @Question - what words/phrasing do I use to describe the predictions using
# nsim = 0 vs nsim >0? expected values given best MLEs of both fixed and random
# effects vs simulated prediction draws sampled from joint precision matrix?
# @Question - Should we just be using OSP draws of random effects for all of
# the shift indicators? The problem right now is we need to use a one sample
# posterior draw of random effects NOT the joint precision matrix to avoid biased
# estimate, correct? And the mechanics of doing this would be that we need to
# use `simulate_new()`(?) to get our draws and manually take our own OSP? Can we
# do this with project and supply the OSP?

# See: https://github.com/sdmTMB/sdmTMB/discussions/431#discussioncomment-12717246
# See: https://github.com/sdmTMB/sdmTMB/discussions/431

# We are not currently simulating from the spatial random effects (i.e., not
# accounting for uncertainty in the sp rf) - worth asking Andrew - may also be
# in the fish and fisheries paper (this is the first `0` in the sim_re)

#' Generate simulated draws with `project()`, which covers both the historical and
#' forecast years in one call. No observation error included. The draws are kept
#' as a `sim_draws` object: the prediction grid plus a cells x sims log-density
#' matrix (one row per grid row), so the indicators below work on the matrix
#' directly rather than a long one-row-per-cell-per-sim table.

#+
#| label: sim-draws
# @Note: only safe to log if `observation_error = FALSE` because `simulate()
# returns the expected density plogis(η₁)·exp(η₂), which is strictly positive
# (plogis output cannot be 0). Zeros only come from the presence/absence draw
# when `observation_error = TRUE`.

sims_re_path <- file.path(model_out_dir, paste0("sims_re-", model_name, "-matrix.rds"))
sims_fe_path <- file.path(model_out_dir, paste0("sims_fe-", model_name, "-matrix.rds"))

refresh_sims <- TRUE # Set for your model: FALSE reuses saved draws for this model_name, if any

# project() aborts when `newdata` has no year after the fit's last year. For a
# historical-only grid, append one throwaway future row and drop it after.
# Historical draws come from the fit alone, not `newdata`, so the extra row
# doesn't change them.
has_future <- any(prediction_grid$year > last_historical_year)
project_grid <- if (has_future) {
  prediction_grid
} else {
  dummy <- prediction_grid[1, ]
  dummy$year <- last_historical_year + 1L
  bind_rows(prediction_grid, dummy)
}

# type = "response" returns the expected density (rows x nsim). For delta models
# it combines both components and includes any family-specific correction (e.g.
# phi for the truncated negative binomials), as predict(type = "response") does.
if (!refresh_sims && file.exists(sims_re_path)) {
  sims_re <- readRDS(sims_re_path)
} else {
  set.seed(2026) # @Question - should we have set seed in project.sdmTMB?
  projections <- project(
    fit,
    newdata = project_grid,
    nsim = 400, # Set for your model --> start low to test, e.g., nsim = 5
    sample_fe = FALSE,
    sample_historical_re = TRUE,
    sample_future_re = TRUE,
    offset = rep(0, nrow(project_grid)),
    type = "response"
  )$est
  projections <- projections[seq_len(nrow(prediction_grid)), , drop = FALSE]

  sims_re <- make_sim_draws(
    prediction_grid,
    log(projections),
    last_historical_year,
    type = "re", model_name = model_name
  )
  saveRDS(sims_re, sims_re_path)
}

# if (!refresh_sims && file.exists(sims_fe_path)) {
#   sims_fe <- readRDS(sims_fe_path)
# } else {
#   set.seed(2026)
#   projections_fe <- project(
#     fit,
#     newdata = project_grid,
#     nsim = 400,
#     sample_fe = FALSE,
#     sample_historical_re = TRUE,
#     sample_future_re = TRUE,
#     future_re = "fix",
#     offset = rep(0, nrow(project_grid)),
#     type = "response"
#   )$est
#   projections_fe <- projections_fe[seq_len(nrow(prediction_grid)), , drop = FALSE]
#
#   sims_fe <- make_sim_draws(
#     prediction_grid,
#     log(projections_fe),
#     last_historical_year,
#     type = "fe", model_name = model_name
#   )
#   saveRDS(sims_fe, sims_fe_path)
# }

sims <- sims_re
# sims <- sims_fe

#' ## Predicted distribution {#predicted-distribution}
#'
#' Median predicted density every five years, across the historical and forecast periods.

#+
#| label: pred-cell
# Per-cell draws pulled from the matrix only for mapping; the indicators below
# never melt the full cells x sims matrix
pred_cell <- sim_draw_slices(
  sims$grid, sims$log_density,
  sims = 3,
  agg = list(median = matrixStats::rowMedians),
  value_name = "log_density"
) |>
  select(time_period, year, cell, region, draw, log_density)

#' ::: {.panel-tabset}
#'
#' ### Map
#'

#+
#| label: pred-map-full-series
#| fig-width: 9
#| fig-height: 5.5
pred_map <- pred_cell |>
  filter(draw == "median") |>
  filter(year %in% seq(2005, 2040,  by = 5)) |>
  left_join(select(grid, cell, region), y = _, by = c("cell", "region")) |>
  tidyr::drop_na(log_density) |>
ggplot() +
  geom_sf(aes(fill = exp(log_density), colour = exp(log_density))) +
  scale_fill_viridis_c(
    name = "Density (kg / km2)",
    # trans = scales::transform_pseudo_log(sigma = 1),
    trans = ggsidekick::fourth_root_power_trans(),
    breaks = c(0, 1, 10, 100, 1000, 10000),
    option = "plasma",
    aesthetics = c("fill", "colour")
  ) +
  facet_wrap(~ year, ncol = 5) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.key.width = unit(0.1, "npc") # for a share of the plot width
  )

pred_map

#' ### Colour-scale transforms
#'
#' Fourth-root vs pseudo-log colour scales on the same map.
#'

#+
#| label: pred-map-compare-trans
#| fig-width: 9
#| fig-height: 15
# tune sigma if needed
compare_trans <- list(
  "fourth root" = ggsidekick::fourth_root_power_trans(),
  "pseudo-log (sigma = 1)" = scales::transform_pseudo_log(sigma = 1),
  "pseudo-log (sigma = 10)" = scales::transform_pseudo_log(sigma = 10)
)

purrr::imap(compare_trans, \(trans, label) {
  pred_map +
    scale_fill_viridis_c(
      name = "Density (kg / km2)",
      trans = trans,
      breaks = c(0, 1, 10, 100, 1000, 10000),
      option = "plasma",
      aesthetics = c("fill", "colour")
    ) +
    ggtitle(label)
}) |>
  patchwork::wrap_plots(ncol = 1)

#' :::

#+
#| label: pred-cell-sf
# For plotting background - make predictions into sf object
pred_cell_sf <- pred_cell |>
  filter(draw == "median") |>
  transmute(time_period, year, cell, region,
            density_km2 = exp(log_density), log_density) |>
  left_join(select(grid, cell, region), y = _, by = c("cell", "region")) |>
  tidyr::drop_na(density_km2)

#' ## Shift indicators {#shift-indicators}
#'
#' Below returns shift indicators by:
#'
#' * time period (historical vs forecast)
#' * region (subregions and full domain ["all"])
#'
#' This could be extended to included additional groupings - e.g., season. We could
#' define a grouping vector above in the data prep.
#'
#' ### Density trend {#density-trend}
#'
#' Trend in the average (per-cell) density over time as estimated by the model:
#' describing whether the typical location holds more or fewer individuals (or
#' more or less biomass) through time.
#'
#' * For dogfish we're modelling biomass (not abundance)
#'
#' * The trend is fit to the mean of log density across cells, not to log total
#' abundance. Under the RW, forecast variance grows with time, so summed abundance
#' is dominated by a few highly uncertain cells and picks up a spurious upward trend
#' (Jensen's inequality). Mean log density is not affected, and using the same
#' indicator for both time periods keeps them comparable.
#'
#' * Interpretation: the slope is the change in mean log density per year, so
#' `exp(slope) - 1` is the proportional change in the geometric-mean density per
#' year. Every cell counts equally on the log scale, so this is not a change in
#' total biomass.

#+
#| label: abundance
#| fig-width: 7
#| fig-height: 4
# @TODO: for lm trends, we aren't accounting for the AR1 process or propagating
# uncertainty - or are we now doing this that we've moved to using nsims > 0?

# Summed abundance is still needed for proportional abundance below
abund_region  <- abundance_by_group(sims, by = "region")
abund_all_raw <- abundance_by_group(sims, by = NULL)
abund_stat    <- sim_stat_bind(abund_region, abund_all_raw)

a_by_region <- summarise_estimates(abund_stat)

ld_stat <- sim_stat_bind(
  log_density_by_group(sims, by = "region"),
  log_density_by_group(sims, by = NULL)
)
ld_lm <- summarise_trend(ld_stat, by = c("time_period", "region"),
                         centre_year = last_historical_year)

# Slope is on the log scale; back-transform to proportional change / year.
# est/lwr/upr are quantiles across sims so exp() is exact; se uses the delta
# method, so it must be computed before `estimate` is overwritten.
density_summary <- ld_lm |>
  filter(term == "centred_year") |>
  transmute(
    indicator = "density",
    name = "Density Trend",
    region,
    time_period,
    se = se * exp(estimate),
    estimate = exp(estimate) - 1,
    lwr = exp(lwr) - 1,
    upr = exp(upr) - 1,
    prob_direction,
    units = "proportional change / year"
  )

ld_all <- log_density_by_group(sims, by = NULL) |>
  summarise_estimates(est_function = mean, probs = c(0.1, 0.9))

# ld_all |>
# ggplot() +
#   aes(x = year, y = est, ymin = lwr, ymax = upr, colour = region, fill = region) +
#   geom_line() +
#   geom_ribbon(colour = NA, alpha = 0.3) +
#   geom_vline(xintercept = last_historical_year, linetype = "dashed", colour = "grey30") +
#   scale_colour_manual(values = blues[["darkest"]]) +
#   scale_fill_manual(values = blues[["mid"]]) +
#   coord_cartesian(expand = FALSE)

ld <- log_density_by_group(sims, by = NULL)            # sim_stat: years x nsim
ld_summary <- summarise_estimates(ld, est_function = mean, probs = c(0.1, 0.9))

ld_draws <- sim_stat_tibble(ld) |> filter(sim %in% 1:40)  # 35 yrs x 400 sims is small to melt

ggplot(ld_summary, aes(x = year, y = est)) +
  geom_line(data = ld_draws, aes(y = mean_log_density, group = sim),
            colour = "#4E79A7", alpha = 0.25, linewidth = 0.35) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "#4E79A7", alpha = 0.2) +
  geom_line(colour = "#08306B", linewidth = 1.2) +
  geom_vline(xintercept = last_historical_year, linetype = "dashed", colour = "grey30") +
  coord_cartesian(expand = FALSE) +
  labs(x = "Year", y = "Average log density")

#' ### Proportional abundance {#proportional-abundance}
#'
#' The percentage of the total abundance/biomass that falls within a given region.
#' Indicates changes in the relative contribution of a region to the overall abundance/biomass.

#+
#| label: proportional-abundance
#| fig-width: 7
#| fig-height: 4
# @Question: best way to propagate uncertainty, since this is a ratio of two estimates? using nsim from same seed comparison does this?
# - should we be getting the ratio from the nsim values?
#@TODO - when moving this into dshift (e.g. get_proportional_abundance()),
#   cli_abort() if n_distinct(sims$grid$region) < 2: with a single region
#   every proportion is 1 (make_sim_draws() fills region = "all" if missing).
# Match each region row to its time_period x year "all" total so the ratio is taken draw-by-draw
idx_all <- match(
  interaction(abund_region$key$time_period, abund_region$key$year, drop = TRUE),
  interaction(abund_all_raw$key$time_period, abund_all_raw$key$year, drop = TRUE)
)
prop_stat <- sim_stat(
  abund_region$key,
  list(prop = abund_region$mats$total_abundance / abund_all_raw$mats$total_abundance[idx_all, , drop = FALSE])
)

p_abund <- summarise_estimates(prop_stat)

prop_trend_stat <- prop_stat
prop_trend_stat$mats$prop <- qlogis(prop_trend_stat$mats$prop)
p_abund_lm <- summarise_trend(prop_trend_stat, by = c("time_period", "region"),
                              centre_year = last_historical_year)

prop_abundance_summary <- p_abund_lm |>
  filter(term == "centred_year") |>
  transmute(
    indicator = "prop_abundance",
    name = "Proportional Abundance Trend",
    region = region,
    time_period = time_period,
    estimate,
    se,
    lwr,
    upr,
    prob_direction,
    units = "" # @Question - halp, thinking in log-odds changes; additional option could be present as percent over time periods?
  )

# @Question - symmetry is good sign because change in proportion should be zero-sum; does that however have implications for how we model the trend?
# - should we modellng historical and forecast trend all in one model?
p_abund_lm |> arrange(term)

ggplot(data = p_abund) +
  aes(x = year, y = est, ymin = lwr, ymax = upr, colour = region, fill = region, group = region) +
  geom_line() +
  geom_ribbon(alpha = 0.3, colour = NA) +
  scale_colour_manual(values = region_colours) +
  scale_fill_manual(values = region_colours) +
  coord_cartesian(expand = FALSE) +
  labs(x = "Year", y = "Proportion of total abundance", colour = "Region", fill = "Region") +
  geom_vline(xintercept = last_historical_year, linetype = "dashed", colour = "grey50")

#' ### Centre of gravity {#centre-of-gravity}
#'
#' Abundance-weighted mean latitude and longitude of a species' distribution: describing the location of the centre of the distribution and reflecting shifts in this location over time
#'
#' For reference from Thorson, Pinsky, & Ward 2016:
#' $$
#' \text{Latitude}_{\text{COG}} = \frac{\sum_{i=1}^{n_s} \hat{d}(s_i) \cdot \text{Latitude}(s_i)}{\sum_{i=1}^{n_s} \hat{d}(s_i)} \qquad (\text{eqn } 2)
#' $$
#'
#' where:
#' * $n_s$ is the number of locations (e.g., grid cells) used to summarize a spatial domain,
#' * $\hat{d}(s_i)$ is the predicted density at location $s_i$, and
#' * $\text{Latitude}(s_i)$ is the latitude for location $s_i$.
#'
#' BUT - prediction grid could have unequal cell areas, so we weight by abundance $= \hat{d}(s_i) \times A_i$ (predicted density $\times$ cell area) :
#' $$
#' \text{X}_{\text{COG}} = \frac{\sum_{i=1}^{n_s} \hat{d}(s_i) \times A_i \times \text{X}(s_i)}{\sum_{i=1}^{n_s} \hat{d}(s_i) \times A_i} \qquad \text{Y}_{\text{COG}} = \frac{\sum_{i=1}^{n_s} \hat{d}(s_i) \times A_i \times \text{Y}(s_i)}{\sum_{i=1}^{n_s} \hat{d}(s_i) \times A_i}
#' $$
#'
#' * $\text{X}(s_i)$ is the UTM Easting (longitude) for location $s_i$.
#' * $\text{Y}(s_i)$ is the UTM Northing (latitude) for location $s_i$.
#' * $\text{A}(s_i)$ is the Area for location $s_i$.
#' * $\text{abundance} = \hat{d}(s_i) \times A_i$ is the Area for location $s_i$.

#+
#| label: get-cog
cog_stat <- sim_stat_bind(
  abundance_by_group(sims, weighted_cols = c("X", "Y")),
  abundance_by_group(sims, weighted_cols = c("X", "Y"), by = NULL)
)
names(cog_stat$mats) <- c("total_abundance", "x", "y")
cog_stat$mats$total_abundance <- NULL

cog <- summarise_estimates(cog_stat)

cog_lm <- summarise_trend(cog_stat, by = c("time_period", "region"),
                          centre_year = last_historical_year) |>
  rename(coord = metric)

cog_summary <- cog_lm |>
  filter(term == "centred_year") |>
  transmute(
    indicator = if_else(coord == "x", "cog-ew", "cog-ns"),
    name      = if_else(coord == "x", "Centre Shift (E/W)", "Centre Shift (N/S)"),
    time_period,
    region,
    estimate,
    lwr,
    upr,
    se,
    prob_direction,
    units     = "km / year"
  )

#+
#| label: cog-map-data
make_cog_segments <- function(points_sf) {
  points_sf <- dplyr::arrange(points_sf, year)
  coords <- sf::st_coordinates(points_sf)
  n <- nrow(coords)
  if (n < 2) return(NULL)  # a single-year group has no segment to draw
  sf::st_sf(
    region      = points_sf$region[-n],
    # a segment belongs to the period it ends in, so the forecast arrows start
    # from the last historical year
    time_period = points_sf$time_period[-1],
    year        = points_sf$year[-n],
    year_end    = points_sf$year[-1],
    geometry = sf::st_sfc(
      purrr::map(seq_len(n - 1), \(i) sf::st_linestring(coords[i:(i + 1), , drop = FALSE])),
      crs = sf::st_crs(points_sf)
    )
  )
}

cog_sf <- cog |>
  gfplot::XY_to_sf(coords = c("est_x", "est_y"), crs_to = st_crs(pred_cell_sf))

cog_segments_sf <- cog_sf |>
  dplyr::group_split(region) |>
  purrr::map(make_cog_segments) |>
  purrr::compact() |>
  purrr::reduce(rbind)

prediction_background <- pred_cell_sf |>
  select(-region) |>
  # filter(year == last_historical_year | year == 2035)
  filter(year == last_historical_year | year == 2026) # last forecast year available

cog_plot <- ggplot() +
  geom_sf(data = pacea::bc_coast, fill = "grey90", linewidth = 0.2) +
  geom_sf(data = prediction_background, aes(fill = density_km2), alpha = 0.4, colour = NA) +
  scale_fill_viridis_c(
    # @todo: visually compare with the previous ggsidekick::fourth_root_power_trans() maps; tune sigma if needed
    trans = scales::transform_pseudo_log(sigma = 10),
    labels = scales::label_number(scale_cut = scales::cut_short_scale()),
    guide = guide_colorbar(title.position = "top", barwidth = unit(3.5, "cm"), barheight = unit(0.3, "cm"))
  ) +
  geom_sf(data = filter(cog_segments_sf, region == "all"), aes(colour = year), linewidth = 0.8,
        arrow = grid::arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_sf_text(
    data = cog_sf |> filter(region == "all") |> slice_max(year, by = time_period),
    aes(label = year), vjust = -0.8, size = 3
  ) +
  scale_colour_viridis_c(option = "magma", end = 0.7) +
  # region_layer +
  labs(colour = "Year", title = "Centre of gravity trajectory, Pacific Spiny Dogfish (WCVI)") +
  gfplot::coord_sf_auto(pred_cell_sf) +
  facet_grid(region ~ time_period)

#+
#| label: cog-map
#| fig-width: 7
#| fig-height: 4
cog_plot +
  theme(
    legend.position = "top",
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    legend.spacing.x = unit(4, "pt")
  ) +
   scale_colour_viridis_c(
    option = "magma", end = 0.7,
    breaks = scales::breaks_pretty(n = 4),
     guide = guide_colorbar(barwidth = unit(3.5, "cm"), barheight = unit(0.25, "cm"))
  ) +
    scale_fill_viridis_c(
    trans = scales::transform_pseudo_log(sigma = 10), # @todo: visually compare with fourth_root_power_trans() maps; tune sigma if needed
    labels = scales::label_number(scale_cut = scales::cut_short_scale()),
    guide = "none") +
    labs(colour = "Year") +
    theme(axis.text = element_blank(),
       strip.text.y = element_blank(),
       plot.title = element_blank()
    )

# fig_dir <- here::here('presentations', 'figs')
# dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
# ggsave(file.path(fig_dir, "cog-dogfish-eg.png"),
#   width = 6.5, height = 3.75
#   )

#+
#| label: cog-map-by-region
#| fig-width: 7
#| fig-height: 9
ggplot() +
  geom_sf(data = pacea::bc_coast, fill = "grey90", linewidth = 0.2) +
  geom_sf(data = prediction_background, aes(fill = density_km2), alpha = 0.4, colour = NA) +
  scale_fill_viridis_c(trans = "log10") +
  geom_sf(data = cog_segments_sf, aes(colour = year), linewidth = 0.8,
        arrow = grid::arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_sf(data = cog_sf |> slice_max(year, by = c(region, time_period)), aes(colour = year), size = 3) +
  scale_colour_viridis_c(option = "magma", end = 0.7) +
  region_layer +
  labs(colour = "Year", title = "Centre of gravity trajectory, Pacific Spiny Dogfish (WCVI)") +
  gfplot::coord_sf_auto(pred_cell_sf) +
  facet_grid(region ~ time_period)

#+
#| label: cog-axis-plots
# These are not plotted right now but we could print them
ew <- ggplot(cog, aes(year, est_x)) +
  geom_point() +
  geom_linerange(aes(ymin = lwr_x, ymax = upr_x)) +
  facet_wrap(~ region)

ns <- ggplot(cog, aes(year, est_y)) +
  geom_point() +
  geom_linerange(aes(ymin = lwr_y, ymax = upr_y)) +
  facet_wrap(~ region)

#' #### Centre of gravity with uncertainty {#cog-uncertainty}
#'
#' An alternative display of the same full-domain ("all") CoG estimates, adding the 95% intervals.
#' The forecast intervals widen under the random walk,
#' which the arrow maps above don't show.
#' The background is one year of median density (`r last_historical_year`),
#' drawn as tiles at the cell centroids rather than polygons to keep the interactive version light.
#'
#' ::: {.panel-tabset}
#'
#' ##### Static
#'
#' For presentations: the trajectory map, with intervals at the first, last historical, and last forecast years,
#' next to easting and northing through time.
#' The time series are re-centred on the historical mean,
#' so the intervals are on the position, not on the change.

#+
#| label: cog-display-data
# CoG and grid X/Y are UTM km; the maps are drawn in UTM metres to match coord_sf()
cog_display <- cog |>
  filter(region == "all") |>
  mutate(across(matches("^(est|lwr|upr)_[xy]$"), \(v) v * 1000))

# Forecast path starts at the last historical point so the two periods join up
cog_path <- bind_rows(
  cog_display,
  cog_display |>
    filter(year == last_historical_year) |>
    mutate(time_period = factor("forecast", levels = levels(cog$time_period)))
)

# Re-centring subtracts a constant from the position and its interval; it is
# not an interval on the change from the historical mean
cog_position <- cog |>
  filter(region == "all") |>
  tidyr::pivot_longer(matches("^(est|lwr|upr|se)_[xy]$"),
                      names_to = c(".value", "axis"), names_sep = "_") |>
  mutate(across(c(est, lwr, upr), \(v) v - mean(est[time_period == "historical"])),
         .by = axis) |>
  mutate(axis = if_else(axis == "x", "Easting", "Northing"))

# As for cog_path: the forecast line and ribbon start from the last historical year
cog_position_joined <- bind_rows(
  cog_position,
  cog_position |>
    filter(year == last_historical_year) |>
    mutate(time_period = factor("forecast", levels = levels(cog$time_period)))
)

# Full cells are square, so the largest area gives the cell size. Split cells
# share the parent cell's X/Y and density, so keep one row per cell.
cell_size_km <- sqrt(max(grid$area))
cog_background <- pred_cell |>
  filter(draw == "median", year == last_historical_year) |>
  distinct(cell, .keep_all = TRUE) |>
  left_join(sf::st_drop_geometry(grid) |> distinct(cell, X, Y), by = "cell") |>
  mutate(
    # Snap centroids to the cell lattice: floating-point noise in X/Y otherwise
    # makes plotly build a huge, mostly empty heatmap matrix (~7 MB vs ~0.25 MB)
    across(c(X, Y), \(v) (min(v) + round((v - min(v)) / cell_size_km) * cell_size_km) * 1000),
    density_km2 = exp(log_density)
  )

# Cropping the coast also keeps the plotly widget small
coast <- pacea::bc_coast |>
  sf::st_transform(sf::st_crs(pred_cell_sf)) |>
  sf::st_crop(sf::st_buffer(sf::st_as_sfc(sf::st_bbox(pred_cell_sf)), 50000))

cog_background_layers <- list(
  geom_tile(data = cog_background, aes(X, Y, fill = density_km2),
            width = cell_size_km * 1000, height = cell_size_km * 1000, alpha = 0.5),
  geom_sf(data = coast, fill = "grey90", linewidth = 0.2),
  scale_fill_viridis_c(
    trans = scales::transform_pseudo_log(sigma = 10),
    breaks = scales::breaks_log(n = 4),
    labels = scales::label_number(accuracy = 1, scale_cut = scales::cut_short_scale()),
    name = paste0("Density (", last_historical_year, ")")
  )
)

#+
#| label: cog-map-static
#| fig-width: 9
#| fig-height: 5.5
# Intervals only at key years: crosses at every year overlap into a blur
cog_key_years <- filter(cog_display, year %in% c(min(year), last_historical_year, max(year)))

cog_map_ci <- ggplot(cog_display) +
  cog_background_layers +
  geom_segment(data = cog_key_years,
               aes(x = lwr_x, xend = upr_x, y = est_y, yend = est_y, colour = year)) +
  geom_segment(data = cog_key_years,
               aes(x = est_x, xend = est_x, y = lwr_y, yend = upr_y, colour = year)) +
  geom_path(data = cog_path, aes(est_x, est_y, linetype = time_period), colour = "grey30") +
  geom_point(aes(est_x, est_y, colour = year, shape = time_period), size = 1.6) +
  geom_text(data = filter(cog_display, year %in% range(year)),
            aes(est_x, est_y, label = year), size = 3, vjust = -0.8, hjust = -0.1) +
  scale_colour_viridis_c(option = "magma", end = 0.7, breaks = scales::breaks_pretty(n = 4)) +
  scale_shape_manual(values = c(historical = 16, forecast = 21)) +
  labs(colour = "Year", shape = NULL, linetype = NULL, x = NULL, y = NULL) +
  guides(
    fill = guide_colourbar(position = "bottom", direction = "horizontal",
                           theme = theme(legend.title.position = "top",
                                         legend.key.width = unit(3.5, "cm"))),
    colour = guide_colourbar(position = "bottom", direction = "horizontal",
                             theme = theme(legend.title.position = "top",
                                           legend.key.width = unit(3.5, "cm"))),
    shape = guide_legend(position = "top"),
    linetype = guide_legend(position = "top")
  ) +
  gfplot::coord_sf_auto(pred_cell_sf)

cog_position_plot <- ggplot(cog_position, aes(year, est)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_vline(xintercept = last_historical_year + 0.5, linetype = "dashed", colour = "grey50") +
  geom_ribbon(data = cog_position_joined,
              aes(ymin = lwr, ymax = upr, fill = time_period), alpha = 0.3) +
  geom_line(data = cog_position_joined, aes(linetype = time_period)) +
  geom_point(aes(shape = time_period), size = 1.2) +
  scale_shape_manual(values = c(historical = 16, forecast = 21), guide = "none") +
  scale_linetype_discrete(guide = "none") +
  scale_fill_manual(values = c(historical = "grey50", forecast = "#D55E00"), guide = "none") +
  facet_wrap(~ axis, ncol = 1) +
  labs(x = NULL, y = "Position relative to historical mean (km)")

cog_static <- cog_map_ci + cog_position_plot +
  plot_layout(widths = c(1.3, 1)) &
  theme(legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"))
cog_static

# ggsave(file.path(fig_dir, "cog-uncertainty-dogfish-eg.png"), cog_static,
#   width = 9, height = 5.5
#   )

#' ##### Interactive
#'
#' Press play or drag the slider to step through years.
#' The point and cross show that year's CoG and 95% interval;
#' the solid (historical) and dashed (forecast) line is the full trajectory.
#' Hover over the point for its values.

#+
#| label: cog-map-interactive
#| results: markup
#| fig-width: 7
#| fig-height: 6
cog_hover <- cog_display |>
  mutate(hover = sprintf(
    "%d (%s)<br>Easting: %.0f km [%.0f, %.0f]<br>Northing: %.0f km [%.0f, %.0f]",
    year, time_period, est_x / 1000, lwr_x / 1000, upr_x / 1000,
    est_y / 1000, lwr_y / 1000, upr_y / 1000
  ))

# Each year's density is drawn as a PNG layout image rather than a heatmap:
# plotly can only animate a heatmap with redraw = TRUE, which blanks the tiles
# every frame, but it swaps layout images without a redraw (~13 KB per year).
# One colour scale spans all years, so colour changes are real density changes.
cog_bg_cells <- pred_cell |>
  filter(draw == "median") |>
  distinct(cell, year, .keep_all = TRUE) |>
  left_join(sf::st_drop_geometry(grid) |> distinct(cell, X, Y), by = "cell") |>
  mutate(col = round((X - min(X)) / cell_size_km) + 1,
         row = round((max(Y) - Y) / cell_size_km) + 1,
         density_km2 = exp(log_density))

cog_bg_trans <- scales::transform_pseudo_log(sigma = 10)
cog_bg_limits <- cog_bg_trans$transform(range(cog_bg_cells$density_km2))
cog_bg_pal <- scales::col_numeric(viridisLite::viridis(256), domain = cog_bg_limits)
cog_bg_dims <- c(nrow = max(cog_bg_cells$row), ncol = max(cog_bg_cells$col))

cog_bg_images <- cog_bg_cells |>
  split(~ year) |>
  purrr::map(\(d) {
    m <- matrix("transparent", cog_bg_dims[["nrow"]], cog_bg_dims[["ncol"]])
    m[cbind(d$row, d$col)] <- cog_bg_pal(cog_bg_trans$transform(d$density_km2))
    # x/y are the top-left corner of the top-left cell, in metres
    list(source = plotly::raster2uri(as.raster(m)), xref = "x", yref = "y",
         x = (min(cog_bg_cells$X) - cell_size_km / 2) * 1000,
         y = (max(cog_bg_cells$Y) + cell_size_km / 2) * 1000,
         sizex = cog_bg_dims[["ncol"]] * cell_size_km * 1000,
         sizey = cog_bg_dims[["nrow"]] * cell_size_km * 1000,
         sizing = "stretch", xanchor = "left", yanchor = "top",
         opacity = 0.5, layer = "below")
  })

# Images have no legend, so an invisible marker trace draws the colour bar
# Log breaks from the near-zero minimum land below the pseudo-log's visible range
cog_bg_breaks <- c(0, 10^seq_len(floor(log10(max(cog_bg_cells$density_km2)))))
cog_bg_legend <- list(
  type = "scatter", mode = "markers", x = c(NA, NA), y = c(NA, NA),
  hoverinfo = "skip", showlegend = FALSE,
  marker = list(
    color = cog_bg_limits, cmin = cog_bg_limits[1], cmax = cog_bg_limits[2],
    colorscale = purrr::map2(seq(0, 1, length.out = 11),
                             viridisLite::viridis(11), list),
    showscale = TRUE,
    colorbar = list(
      title = list(text = "Density"),
      tickvals = cog_bg_trans$transform(cog_bg_breaks),
      ticktext = scales::label_number(accuracy = 1,
                                      scale_cut = scales::cut_short_scale())(cog_bg_breaks),
      tickfont = list(size = 12), len = 0.5, thickness = 15
    )
  )
)

# `frame` and `text` are plotly aesthetics; ggplot2 warns that it ignores them
cog_map_frames <- suppressWarnings(
  ggplot(cog_hover) +
    geom_sf(data = coast, fill = "grey90", linewidth = 0.2) +
    geom_path(data = cog_path, aes(est_x, est_y, linetype = time_period),
              colour = "grey40", linewidth = 0.4) +
    # plotly needs xend/yend given explicitly
    geom_segment(aes(x = lwr_x, xend = upr_x, y = est_y, yend = est_y, frame = year),
                 colour = "#D55E00") +
    geom_segment(aes(x = est_x, xend = est_x, y = lwr_y, yend = upr_y, frame = year),
                 colour = "#D55E00") +
    geom_point(aes(est_x, est_y, frame = year, text = hover), colour = "#D55E00", size = 3) +
    labs(linetype = NULL, x = NULL, y = NULL) +
    gfplot::coord_sf_auto(pred_cell_sf)
)

cog_widget <- plotly::ggplotly(cog_map_frames, tooltip = "text") |>
  plotly::animation_opts(frame = 500, transition = 0, redraw = FALSE) |>
  plotly::animation_slider(currentvalue = list(prefix = "Year: ")) |>
  plotly::plotly_build()

# Appended last so the frames' trace indices are unchanged
cog_widget$x$data <- c(cog_widget$x$data, list(cog_bg_legend))
cog_widget$x$layout$images <- list(cog_bg_images[[1]])
cog_widget$x$frames <- purrr::map(cog_widget$x$frames, \(f) {
  f$layout <- list(images = list(cog_bg_images[[f$name]]))
  f
})
cog_widget

#' :::

#' ### Area occupied {#area-occupied}
#'
#' Total area containing 90\% of a species' abundance/biomass: describing how spread out a population is and indicating expansion or contraction in regional occupancy through time
#'
#' Three ways to display it on the shiny app plot:
#'
#' - [x] Area used (%) (by regions)
#' - [x] Area used (km2)
#' - [x] Area Efficiency

#+
#| label: area-occupied
# Linear interpolation (approx) at each threshold, like is done for range edges,
# rather than choosing the cell before (as in Halibut paper) or after the threshold is crossed
thresholds <- c(50, 75, 90, 95)

eao_stat <- sim_stat_bind(
  get_area_occupied_sims(sims, thresholds, by = "region"),
  get_area_occupied_sims(sims, thresholds, by = NULL)
)

quantile_eao <- summarise_estimates(eao_stat)

eao_metric_meta <- tibble::tribble(
  ~metric,             ~name,                  ~units,
  "area_threshold",    "Area occupied",        "km^2^ / year",
  "percent_area_used", "Percent of area used", "logit / year",
  "area_efficiency",    "Area efficiency",        "km^2^ / kg or count"
)

# Only percent_area_used is logit-transformed before the trend fit;
# area_threshold (km2) and area_efficiency (km2 / biomass unit) stay on their raw scale
eao_lm_stat <- eao_stat
eao_lm_stat$mats$percent_area_used <- qlogis(eao_lm_stat$mats$percent_area_used)
eao_lm <- summarise_trend(eao_lm_stat, by = c("time_period", "region", "threshold"),
                          centre_year = last_historical_year) |>
  left_join(eao_metric_meta, by = "metric")

eao_summary <- eao_lm |>
  filter(term == "centred_year") |>
transmute(
    indicator = paste0("eao-", metric, "-", threshold),
    name      = paste0(name, " (", threshold, "%)"),
    time_period,
    region,
    estimate,
    lwr,
    upr,
    se,
    prob_direction,
    units
  )

# @Note to self - as a species becomes less patchy (less aggregated), area efficiency should increase because it takes more area to hold X% of the population; dividing the area threshold by abundance standardises this effect from total abundance (i.e., without it, as total abundance increases it obviously takes more area to hold the same amount of individuals)

#+
#| label: plot-area-occupied
plot_area_metric <- function(df, colour_var, facet_var = NULL,
                             title = NULL,
                             boundary_year = last_historical_year) {
  p <- ggplot(df) +
    aes(x = year, y = est, ymin = lwr, ymax = upr,
        colour = {{ colour_var }}, fill = {{ colour_var }},
        group = {{ colour_var }}) +
    geom_vline(xintercept = boundary_year, linetype = 2, colour = "grey60") +
    geom_line() +
    geom_ribbon(alpha = 0.2, colour = NA) +
    scale_x_continuous(expand = expansion()) +
    labs(y = NULL, title = title)

  if (!rlang::quo_is_null(rlang::enquo(facet_var))) { # enquo captures without evaluating; then can check if quo is null; no need to evaluate/check whether column exists
    p <- p + facet_wrap(vars({{ facet_var }}), ncol = 1, scales = "free_y")
  }
  p
}

quantile_eao_long <- quantile_eao |>
  tidyr::pivot_longer(
    cols = -c(time_period, region, year, threshold),
    names_to = c(".value", "metric"),
    names_pattern = "(est|lwr|upr|se)_(.*)"
  )

# One plot per metric (different y-units). Filter to the metric HERE,
# not inside the function. pmap over the meta table so title = the
# human-readable name and units are available if you want them.
area_plots <- purrr::pmap(eao_metric_meta, \(metric, name, units) {
  quantile_eao_long |>
    filter(region != "all") |> # only look at subregions
    filter(.data$metric == .env$metric, threshold == 90) |>
    plot_area_metric(
      colour_var = region,
      facet_var = NULL,
      title = name
    ) +
    scale_colour_manual(values = region_colours) +
    scale_fill_manual(values = region_colours)
})

#+
#| label: plot-area-occupied-composite
#| fig-width: 7
#| fig-height: 8
patchwork::wrap_plots(area_plots, ncol = 1) +
  patchwork::plot_layout(guides = "collect")

#+
#| label: plot-area-occupied-individual
#| eval: false
#| echo: false
area_plots[[1]]
area_plots[[2]]
area_plots[[3]]

#' ### Range edge {#range-edge}
#'
#' * Change in the position of the southernmost (trailing, 5% quantile) range edge and northernmost (leading, 95% quantile) range edge of modeled species' distribution
#'
#' * Trailing edge (5% quantile): the latitude beyond which (southward) no more than
#'   5% of the population's (density-weighted) abundance extends.
#'
#' * Leading edge (95% quantile): the latitude beyond which (northward) no more than
#'   5% of the population's (density-weighted) abundance extends.
#'
#' * What is this really meaning when we have only a small part of the distribution??
#'
#' * Not calculated by region
#'
#'
#' $$\frac{\sum_{i \le k} d_i A}{\sum_i d_i A} = \frac{A\sum_{i \le k} d_i}{A\sum_i d_i} = \frac{\sum_{i \le k} d_i}{\sum_i d_i}$$
#' But we may have unequal area grid cells - e.g., the HBLL? Though realistically this might be the only case where this actually happens.
#'
#' So we need:
#'
#' $$\frac{\sum_{i \le k} d_i A}{\sum_i d_i A}$$

#+
#| label: range-edges
# step 1 - order spatial locations along specified axis (Y = N/S (N > S); X = E/W (W > E))
# step 2 - calculate cumulative proportion of total density (for unequal area - abundance) along that axis
# step 3 - Find positions where cumulative proportion equals target quantities (5%, 95%)
# step 4 - Summarise from simulations for uncertainty

# @Question - do we want/need the EW range?
# @Question - does the distance along coast make more sense? e.g., see Fredston et al. 2021

range_edge_quantiles <- c(trailing = 0.05, leading = 0.95)

# by = NULL (default): full domain only, labelled region = "all"
range_ns_stat <- get_range_edge_sims(sims, rank_var = Y, quantiles = range_edge_quantiles)
range_ew_stat <- get_range_edge_sims(sims, rank_var = X, quantiles = range_edge_quantiles)

range_edge_NS <- summarise_estimates(range_ns_stat)
range_edge_EW <- summarise_estimates(range_ew_stat)

range_NS_lm <- summarise_trend(range_ns_stat, by = c("time_period", "region", "edge"),
                               centre_year = last_historical_year)
range_EW_lm <- summarise_trend(range_ew_stat, by = c("time_period", "region", "edge"),
                               centre_year = last_historical_year)

edge_meta <- tibble::tribble(
  ~axis, ~edge,      ~indicator,   ~name,
  "NS",  "leading",  "edge-north", "Edge Shift (N)",
  "NS",  "trailing", "edge-south", "Edge Shift (S)",
  "EW",  "leading",  "edge-west",  "Edge Shift (W)", # do these names change depending on coast?
  "EW",  "trailing", "edge-east",  "Edge Shift (E)"
)

edge_summary <- bind_rows(
  range_NS_lm |> mutate(axis = "NS"),
  range_EW_lm |> mutate(axis = "EW")
) |>
  filter(term == "centred_year") |>
  left_join(edge_meta, by = c("axis", "edge")) |>
  transmute(
    indicator,
    name,
    time_period,
    region,
    estimate,
    lwr,
    upr,
    se,
    prob_direction,
    units = "km / year"
  )

#+
#| label: approx-scratch
#| eval: false
#| echo: false
# @Note: no zero-abundance failsafe here, unlike sdmTMB's `if (total_dens > 0)` guard: https://github.com/pbs-assess/sdmTMB/blob/891d8e7f914759338ef91d078032ee85d2ed778b/R/get-range-edge.R#L201-L202
# For `approx()`: `rule` controls out-of-range xout (a quantile outside [min(cumul_prop), max(cumul_prop)]):
#   rule = 1 -> NA           (refuse to extrapolate; edge is off-grid)
#   rule = 2 -> nearest end  (clamp to the boundary cell's Y) --> what sdmTMB does

# # @Notes - me understanding how approx maps to the get-range-edge.R code L. 211 - 231
# # approx example:
# cumul_prop     <- c(0.05, 0.20, 0.45, 0.70, 0.90, 1.00)   # x: the CDF
# axis_ordered <- c(5300, 5302, 5304, 5306, 5308, 5310)   # y: northing
# q <- 0.99                                                # target proportion
# cross_idx <- which(cumul_prop >= q)[1]
# idx1 <- cross_idx - 1
# idx2 <- cross_idx

# prop1 <- cumul_prop[idx1]
# prop2 <- cumul_prop[idx2]
# axis1 <- axis_ordered[idx1]
# axis2 <- axis_ordered[idx2]

# # Interpolate
# weight <- (q - prop1) / (prop2 - prop1) # oh, this says q is a third of the way between prop1 and prop2
# edge_pos <- axis1 + weight * (axis2 - axis1) # add 1/3 of the difference between the cross id axis values
# edge_pos
# approx(cumul_prop, axis_ordered, xout = q, rule = 2)$y

# Understanding the approx rules
# q = 0.02  | rule=1:     NA | rule=2:   5300 | sdmTMB:   5300   <- BELOW range: southernmost cell alone already holds >2% -> trailing edge is off-grid
# q = 0.05  | rule=1:   5300 | rule=2:   5300 | sdmTMB:   5300   <- exactly on the first point
# q = 0.50  | rule=1: 5304.4 | rule=2: 5304.4 | sdmTMB: 5304.4   <- interior (interpolation); rule irrelevant
# q = 0.975 | rule=1: 5309.5 | rule=2: 5309.5 | sdmTMB: 5309.5   <- interior; upper quantiles are ALWAYS interior since cum_prop reaches 1.0
# q = 1.00  | rule=1:   5310 | rule=2:   5310 | sdmTMB:   5310   <- exactly on the last point (== max), so NOT out of range -> not NA
# q > 1.00  | rule=1:     NA | rule=2:   5310 | sdmTMB:     NA   <- only here does rule=1 give NA; but this doens't apply because we are looking at quantiles (so q <=1 )

#' ### Average depth {#average-depth}
#'
#' * Density-weighted average depth (50th percentile). Indicates changes in depth niche over time

#+
#| label: mean-depth
#| fig-width: 9
#| fig-height: 3.5
# @Question - mean depth, not mean log_depth correct?
depth_stat <- sim_stat_bind(
  abundance_by_group(sims, weighted_cols = "depth_m"),
  abundance_by_group(sims, weighted_cols = "depth_m", by = NULL)
)
names(depth_stat$mats) <- c("total_abundance", "mean_depth")
depth_stat$mats$total_abundance <- NULL

mean_depth_sims <- summarise_estimates(depth_stat)

ggplot(data = mean_depth_sims) +
  aes(x = year, y = est, ymin = lwr, ymax = upr, groups = region) +
  geom_line() +
  geom_ribbon(alpha = 0.3) +
  scale_y_reverse() +
  labs(x = "Year", y = "Mean depth") +
  facet_wrap(~ region)

depth_lm <- summarise_trend(depth_stat, by = c("time_period", "region"),
                            centre_year = last_historical_year)

depth_summary <- depth_lm |>
  filter(term == "centred_year") |>
  transmute(
    indicator = "depth",
    name = "Depth Trend",
    time_period,
    region,
    estimate,
    lwr,
    upr,
    se,
    prob_direction,
    units = "m / year"
  )

#' ## Summary for the Shiny indicator wheel {#shiny-outputs}
#'
#' Note - these are results from simple linear models - the response has not been scaled with `scale()`.

#+
#| results: markup

bind_rows(
  density_summary,
  prop_abundance_summary,
  eao_summary |> filter(grepl("90", indicator)), # use 90% threshold for now
  cog_summary,
  edge_summary,
  depth_summary) |>
  select(name, time_period, region, estimate, se, units) |>
  mutate(across(c(estimate, se), ~ signif(.x, 3))) |>
  knitr::kable(
    col.names = c("Indicator", "Time period", "Region", "Estimate", "SE", "Units"), # option to add prob_value
    align = "llllrrl",
    booktabs = TRUE
  ) |>
  kableExtra::kable_styling(latex_options = c("repeat_header"), font_size = 8) |>
  kableExtra::column_spec(2, width = "4cm") |>
  kableExtra::column_spec(3, width = "1.5cm") |>
  kableExtra::column_spec(4, width = "1.3cm") |>
  kableExtra::column_spec(5, width = "1.7cm") |>
  kableExtra::column_spec(6, width = "1.7cm")
