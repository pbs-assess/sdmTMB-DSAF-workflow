#' ---
#' title: "1. Data Preparation"
#' execute:
#'   echo: true
#'   warning: false    # hide warnings
#'   message: false    # hide messages (e.g. package load chatter)
#' ---

#| include: false
knitr::opts_chunk$set(results = "hide")

#+
# Setup
library(dplyr)
library(sdmTMB)
library(ggplot2)
library(sf)

source(here::here("R", "00-settings.R"))
source(here::here("R", "functions.R"))

#' ### Overview {#overview}
#'
#' This document reads four inputs: survey sets, a survey grid, and two covariate files (depth and bottom temperature).
#' It attaches the covariates to the sets and to the grid, and saves two outputs:
#'
#' * **Survey sets with covariates** (`<species>.rds`) are the data the model is fitted to in 02.
#' * **Grid covariates** (`grid-covariates.rds`), one row per grid cell and year,
#'   are joined to the grid geometry to build the prediction grid in 02 (historical years) and 03 (forecast years).
#'
#' Any input can be swapped by changing its file path under [Inputs](#inputs),
#' e.g. another survey's sets, a different bottom temperature source instead of GLORYS, or another survey grid (e.g., different regions).
#' Survey sets from a source other than surveyjoin will have different column names and units.
#' Edit the transmute() in [Survey sets](#survey-sets) so it produces the same columns
#' (survey_abbrev, event_id, year, date, longitude, latitude, catch_weight, area_swept in km²).
#'
#' In this example, each covariate file is attached to both the sets and the grid, so the model is fitted and predicted **from the same covariate product**.
#' This avoids bias from mixing data sources.
#' The depth recorded at each set is still kept, as `depth_insitu`, so the product's skill can be checked against it
#' (and the same could be done for other covariates measured in situ).
#'
#'
#' ### Inputs {#inputs}
#'
#' * Covariates are attached with `attach_covariate()` (`dshift` package; the covariate standard is in `?dshift::attach_covariate`).
#'
#' #### Choosing inputs {#choosing-inputs}
#'
#' **Survey sets.**
#' Every set in `sets_file` is prepared, whichever surveys it holds.
#' Which surveys go into the model is decided in 02, so a file with several surveys can be prepared once and subset later.
#'
#' **Covariate files.**
#' Each covariate file is used for both the sets and the grid, so pick one product per covariate that covers the fitted years and the forecast years.
#' Depth is static (GEBCO is likely to be the standard).
#' Bottom temperature is monthly (e.g. GLORYS).
#'
#' **Prediction month (`predict_month`).**
#' Sets get the covariate layer for the month of their tow date.
#' Grid cells, which have no date, will need a month to predict at.
#' How to choose it depends on the model, and if you want to average over multiple months:
#'
#' * *No season term in the model* (as in the dogfish example):
#'   use the month the survey mostly samples, so the covariate effects are predicted under the conditions they were estimated in.
#'   SYN WCVI sets are from late May to June, so this is `6`.
#' * *Season or month in the model* (a factor, a spatially varying coefficient, or a smooth such as `s(month)`):
#'   use the reference season or month the grid is predicted at in 02/03, so temperature and season refer to the same time
#'   (e.g. `7` with `season = "Summer"` for the July DFO Maritimes survey).
#' * *Averaging over several months* (e.g. 6:7):
#'   each year's grid temperature is the mean of those months' layers in that year, here June and July.
#'
#' **Covariate years (`max_forecast_year`).**
#' Grid covariates are extracted from the first survey year to the earlier of `max_forecast_year` and the last year the temperature file covers.
#' The forecast horizon itself is set in 03 (`forecast_end_year`) and can't go past this.
#' The cap is set here because this is where the grid covariates are extracted.
#'
#' **Tracking sources (`data_sources`).**
#' The outputs use fixed filenames, so re-rendering with other inputs overwrites them.
#' Each saved object carries a record of the files and settings it was built from,
#' and `check_data_sources()` in 02 and 03 stops if the fit and prediction steps were given outputs from different inputs.
#' This is probably temporary.

#+
#| code-fold: false
species <- "dogfish"
# species <- "pacific-cod" # @todo: add surveyjoin download

# Survey sets ------------------------------------------------------------------
sets_file <- file.path(data_gen_dir, "dogfish-syn-wcvi-sets.rds") # committed; from download-surveyjoin-data.R
# sets_file <- file.path(data_gen_dir, "dogfish-survey-sets.rds") # all surveys: run download-surveyjoin-data.R
# All sets in the file are prepared; which surveys to model is chosen in 02

# Covariate sources ------------------------------------------------------------
# Depth (GEBCO is probably going to be standard)
depth_file <- file.path(data_raw_dir, "gebco-depth.nc") # static; see demo-00-get-GEBCO.R
# depth_file <- file.path(data_gen_dir, "trond-depth.nc") # see format-trond.R

# Bottom temperature
temp_file <- file.path(data_raw_dir, "glorys-bottom-temp-monthly.nc") # monthly; see demo-00-get-GLORYS.R
# temp_file <- file.path(data_gen_dir, "trond-bottom-temp-june-yearly.nc") # one layer per year; see format-trond.R

# Grid and prediction ----------------------------------------------------------
# These are prediction choices, but they are made here because the grid's
# covariates are extracted here.
grid_file <- file.path(data_gen_dir, "dogfish-poly-grid.rds") # sf polygons, geometry only; from demo-00-get-survey-grid.R

# Prediction month for monthly covariates. Sets get the layer for their own tow
# date; the grid has no dates, so it gets this month's layer in each year.
# - If month not needed: NULL. (`attach_covariate()`)
# - If a vector of months (e.g. 6:7) is provided, they are averaged within each year.
predict_month <- 6 # SYN WCVI sets are late May to June

# Covariate years run from the first survey year to the earlier of this cap and
# the last year the covariates cover. The forecast horizon itself is set in 03
# (forecast_end_year) and can't go past this.
max_forecast_year <- 2060
covariate_end_year <- min(max_forecast_year, max(as.integer(format(terra::time(terra::rast(temp_file)), "%Y"))))

# Attached to every saved object and checked downstream (check_data_sources()):
# outputs use fixed filenames, so a re-render with other sources overwrites them
data_sources <- list(
  sets = basename(sets_file),
  grid = basename(grid_file),
  depth = basename(depth_file),
  bottom_temp = basename(temp_file),
  predict_month = predict_month,
  covariate_end_year = covariate_end_year,
  created = Sys.time()
)

#' ### Survey sets {#survey-sets}
#'
#' * Data used for model fitting.
#'
#' * Survey sets are from `surveyjoin` (`download-surveyjoin-data.R`): one row per set with its tow date, zeros included.
#'   Columns are mapped to the names used downstream below; this is the step to adapt for your own survey data.
#'
#' * Each set gets depth at its location and bottom temperature from the input data layers indicated in [Inputs](#inputs).
#'   These are extracted at the value closest to the set date (which in this case is the month of the set).
#'
#' * Visual check: map set bottom temperatures by year.

#+
#| code-fold: false
sets <- readRDS(sets_file)
if (any(sets$effort_units != "ha")) {
  cli::cli_abort("Expected effort in ha; got {.val {unique(sets$effort_units)}}.")
}

# Map the survey's columns to the names used downstream: catch_weight (kg),
# area_swept (km2, for the offset), and X/Y (km) in the grid's CRS so sets and
# grid share coordinates. Sets keep their tow date, which picks the matching
# month of a monthly covariate.
# Depth for the fit comes from depth_file, extracted the same way as on the
# grid, so the model is fit and predicted with one depth source. The recorded
# set depth is kept as depth_insitu for comparison only.
dat_sf <- sets |>
  transmute(
    survey_abbrev = factor(survey_name),
    event_id, # unique fishing event
    year,
    date = as.Date(date),
    longitude = lon_start,
    latitude = lat_start,
    depth_insitu = depth_m,
    catch_weight,
    area_swept = effort / 100 # ha to km2
  ) |>
  sdmTMB::add_utm_columns(
    ll_names = c("longitude", "latitude"),
    utm_crs = utm_crs, # specified in 00-settings.R
    units = "km"
  ) |>
  sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) |>
  attach_covariate(depth_file, "depth_m", method = "bilinear") |>
  attach_covariate(temp_file, "bottom_temp", date_col = "date") |>
  filter(depth_m > 0) |> # also drops sets outside the depth raster (NA)
  filter(!is.na(bottom_temp)) |> # no value where the temperature product treats a nearshore set as land, or outside its years
  mutate(log_depth = log(depth_m))

dat <- sf::st_drop_geometry(dat_sf)

glimpse(dat)

#' `r nrow(sets) - nrow(dat)` of `r nrow(sets)` sets were dropped because they had
#' no depth value (outside the depth raster or at depth ≤ 0)
#' or no bottom temperature value (treated as land by the temperature product, or outside its years).

#+
#| label: wcvi-survey-set-bottom-temp

ggplot(dat_sf) +
  geom_sf(data = pacea::bc_coast) +
  geom_sf(aes(colour = bottom_temp)) +
  facet_wrap(~ year) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 2)) +
  theme(legend.position = "bottom") +
  ggtitle("Survey set bottom temperatures") +
  viridis::scale_colour_viridis(
    option = "plasma",
    name = "Bottom temperature (°C)",
    guide = guide_colourbar(
      barwidth = unit(6, "cm"),
      barheight = unit(0.4, "cm"),
      title.vjust = 0.9,
      direction = "horizontal"
    )
  ) +
  gfplot::coord_sf_auto(dat_sf, buffer = 10000)

#' ### Grid covariates {#grid-covariates}
#'
#' * Data used for predicting/projecting
#'
#' * The survey grid (`demo-00-get-survey-grid.R`) carries no covariates.
#'   It is an sf object, already split by region, with:
#'     * `cell`: grid cell ID (duplicated where a region boundary splits a cell)
#'     * `region`: e.g., NAFO divisions;
#'       here a toy N/S split of WCVI ("WCVI N", "WCVI S"; `R/make-wcvi-region-polygons.R`) to work through multi-region indicators downstream
#'     * `X`, `Y`: in UTM kilometres (zone set in `00-settings.R`); for a split cell, the centroid of the whole cell
#'     * `area`: in km², per region piece
#'     * `geometry`: sf polygon geometry
#'
#' * Covariates are extracted once per whole cell (at its shared `X`/`Y`) and joined back to the region pieces by `cell`,
#'   so both halves of a split cell get the same values.
#'   Depth is static, so it is extracted first;
#'   cells are then expanded to one row per year (first survey year to `covariate_end_year`: the last covariate year, capped at `max_forecast_year`),
#'   and each year gets bottom temperature from its `predict_month` layer.
#'
#' * `grid_covariates` holds raw (unscaled) covariates for all years.
#'   The model-specific steps (scaling with the fit's means/SDs, setting factor reference levels)
#'   happen when the prediction grid is built from `grid` + `grid_covariates`: in 02 for the fitted years and in 03 for the forecast years.
#'
#' * No depth filter is needed on the grid:
#'   `demo-00-get-survey-grid.R` already clips its footprint to the GEBCO depth range sampled by the sets.

grid <- readRDS(grid_file)
# Set X/Y (utm_crs, 00-settings.R) and grid X/Y must share a CRS for the mesh
# and predictions to line up
if (sf::st_crs(grid) != sf::st_crs(utm_crs)) {
  cli::cli_abort("{.file {basename(grid_file)}} is not in {.code utm_crs} (EPSG:{utm_crs}); rebuild it with {.file demo-00-get-survey-grid.R}.")
}

# Centroids of the whole (unsplit) cells; the covariates are attached here and
# joined back to the region pieces by `cell`.
grid_covariates <- grid |>
  sf::st_drop_geometry() |>
  distinct(cell, X, Y) |>
  mutate(x_m = X * 1000, y_m = Y * 1000) |> # grid CRS is in m
  sf::st_as_sf(coords = c("x_m", "y_m"), crs = sf::st_crs(grid)) |>
  attach_covariate(depth_file, "depth_m", method = "bilinear") |>
  tidyr::expand_grid(year = min(dat$year):covariate_end_year) |> # static depth first, so it's extracted once per cell
  sf::st_as_sf() |>
  attach_covariate(temp_file, "bottom_temp", method = "simple", month = predict_month) |>
  sf::st_drop_geometry() |>
  mutate(log_depth = log(depth_m))

# How many cells have missing covariate data?
grid_covariates |>
  filter(year == min(year)) |>
  summarise(n_cells = n(), na_depth = sum(is.na(depth_m)), na_temp = sum(is.na(bottom_temp)))

#+
#| label: bottom-temp-map

# The values the model gets, every 4th year; grey cells have no value
temp_plot <- grid |>
  left_join(
    filter(grid_covariates, year %in% seq(min(year), max(year), by = 4)),
    by = c("cell", "X", "Y"),
    relationship = "many-to-many"
  )

ggplot() +
  geom_sf(data = temp_plot, aes(fill = bottom_temp), colour = NA) +
  geom_sf(data = pacea::bc_coast) +
  facet_wrap(~year) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 2)) +
  theme(legend.position = "bottom") +
  ggtitle(paste("Bottom temperature on the grid:", if (is.null(predict_month)) "yearly layers" else paste(month.name[predict_month], collapse = ", "))) +
  viridis::scale_fill_viridis(
    option = "plasma",
    name = "Bottom temperature (°C)",
    na.value = "grey70",
    guide = guide_colourbar(
      barwidth = unit(6, "cm"),
      barheight = unit(0.4, "cm"),
      title.vjust = 0.9,
      direction = "horizontal"
    )
  ) +
  gfplot::coord_sf_auto(grid)

#+
#| label: grid-covariates-map

# One year joined back to the polygons; grey cells have no covariate value
grid |>
  left_join(filter(grid_covariates, year == max(dat$year) + 1), by = c("cell", "X", "Y")) |>
  ggplot() +
  geom_sf(aes(fill = depth_m, colour = region)) +
  scale_fill_viridis_c(trans = "log10")

#' ### Save prepared data for species distribution modelling {#save-outputs}

attr(dat, "data_sources") <- data_sources
attr(grid_covariates, "data_sources") <- data_sources
attr(grid, "data_sources") <- data_sources

# Survey sets with covariates
saveRDS(dat, file = file.path(model_input_dir, paste0(species, ".rds")))

# Raw covariates per grid cell and year (no geometry); joins to grid by `cell`
saveRDS(grid_covariates, file = file.path(model_input_dir, "grid-covariates.rds"))

# Grid geometry (cell x region), re-saved with data_sources so 03 can check it
# matches the fit and covariates
saveRDS(grid, file = file.path(model_input_dir, "grid.rds"))

#' * Species survey data with covariates (depth, log depth, bottom temperature) [data.frame]
#'
#' * Grid covariates: one row per `cell` x `year` (fitted and forecast years),
#'   with `X`/`Y`, `depth_m`, `log_depth` and `bottom_temp` [data.frame]
#'
#' * Grid geometry: one row per `cell` x `region`, with `X`/`Y`, `area` and `geometry` [sf].
#'   A tagged copy of `grid_file`, so 03 doesn't read the demo-00 output directly
#'
#' * Each saved object carries a `data_sources` attribute (survey, grid and covariate files);
#'   `check_data_sources()` in 02 and 03 confirms they match
