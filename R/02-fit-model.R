#' ---
#' title: "2. Model Fitting"
#' execute:
#'   echo: true       # code shown, collapsed (code-fold in _quarto.yml)
#'   warning: false    # hide warnings
#'   message: false    # hide messages (e.g. package load chatter)
#' ---

#| include: false
knitr::opts_chunk$set(results = "hide")

#+
# Setup
library(dplyr)
library(ggplot2)
library(sdmTMB)
library(sf)

source(here::here("R", "00-settings.R"))
source(here::here("R", "functions.R"))

#' ### Overview {#overview}
#'
#' This document fits spatiotemporal species distribution models with sdmTMB to the survey sets prepared in 01,
#' demonstrates some fit diagnostics (in progress), and maps predictions over the survey grid for the fitted (historical) years.
#'
#' * **Inputs** are the two outputs of 01: survey sets with covariates (`dogfish.rds`) and grid covariates (`grid-covariates.rds`).
#' * **Outputs** are the saved model fits (`fit_dir`), which 03 reads to forecast and compute the shift indicators.
#'
#' The example is Pacific Spiny Dogfish catch weight in the WCVI synoptic trawl survey,
#' modelled as a function of depth and bottom temperature.
#' It is a placeholder for testing the workflow, not a model for advice.
#'
#' ### Data {#data}
#'
#' Covariates are centred and scaled here, after any final filtering, rather than in 01.
#' Data are often subset right before fitting, so scaling means the scaling is done to the fitted data.
#' It also means the means and SDs are those of the fitted data,
#' so the prediction code below (and in 03) can recover them from `fit$data`.
#' Any new data must be scaled with these same values.
#' See [01](01-data-prep.R) for attaching different covariates.

#+
dog <- readRDS(file.path(model_input_dir, "dogfish.rds"))
grid_covariates <- readRDS(file.path(model_input_dir, "grid-covariates.rds")) # used for diagnostics - NOT model fitting
check_data_sources(dog = dog, grid_covariates = grid_covariates) #@todo: Not sure how I feel about this function / method of checking

# Surveys to model.
# In this case, the dogfish example has only 1 survey region so this is redundant
surveys_use <- "SYN WCVI"
# surveys_use <- c("SYN WCVI", "SYN QCS", "SYN HS", "SYN WCHG")  # all BC synoptic; set sets_file in 01 to dogfish-survey-sets.rds and use a grid covering these surveys

# * droplevels() so a survey_abbrev term would not get levels with no data.
# * Filter before scaling so the means/SDs come from the data that are fitted.
#   Any newdata must be scaled with these same means/SDs, taken from fit$data (see the prediction grids below and in 03).
dog <- dog |>
  filter(survey_abbrev %in% surveys_use) |>
  droplevels() |>
  mutate(
    log_depth_scaled = (log_depth - mean(log_depth)) / sd(log_depth),
    bottom_temp_scaled = (bottom_temp - mean(bottom_temp)) / sd(bottom_temp)
  )

#' ### Fit candidate models {#fit-models}
#'
#' All candidates share the same mesh and fixed effects:
#' * quadratic terms for scaled log depth and scaled bottom temperature,
#' * log area swept as an offset so predictions are density (catch weight per km²).
#'
#' These models differ in observation family and in the spatiotemporal field:
#'
#' * **Family.** Delta models (delta-lognormal, delta-generalized-gamma) fit encounter and positive catch as two components.
#'   The Tweedie model fits them in a single linear predictor, for testing single lp in 03-get-shift-indicators.
#' * **Spatiotemporal field.** AR1 and random-walk (RW) fields
#'
#' Fitting can be slow, so the fits are wrapped in `if (FALSE)` and saved to `fit_dir`;
#' this document reads the saved fits if available.
#' Set the block to `TRUE` (or run it interactively) to refit.
#' Each fit is saved with the `data_sources` it was fitted to, so 03 can check it is reading matching inputs.

#+
#| code-fold: show
#@todo - clean up models and maybe follow cod workflow more closely; maybe switch to larger surveyjoin dataset?
# small dataset likely requires building up from simple model
dog_mesh <- make_mesh(data = dog, xy_cols = c("X", "Y"), cutoff = 10) # can make smaller later

missing_years <- min(dog$year):max(dog$year)

if (FALSE) {
  fit_dln_ar1 <-
    sdmTMB(
      formula = catch_weight ~ 1 + poly(log_depth_scaled, 2, raw = TRUE) + poly(bottom_temp_scaled, 2, raw = TRUE),
      offset = log(dog$area_swept),
      family = delta_lognormal(type = "poisson-link"),
      data = dog,
      mesh = dog_mesh,
      spatial = "on",
      spatiotemporal = "ar1",
      time = "year",
      # time_varying = ~ 1, # @todo: likely requires a prior on sigma_V
      # time_varying_type = "rw",
      extra_time = missing_years,
      anisotropy = FALSE, # @todo: test TRUE later
      share_range = TRUE, # @todo: test FALSE later
      control = sdmTMBcontrol(collapse_spatial_variance = TRUE),
      silent = FALSE
    )
  meep()
  sanity(fit_dln_ar1)
  structure(fit_dln_ar1, data_sources = data_sources) |> saveRDS(file.path(fit_dir, "dogfish-dln-ar1.rds"))

  fit_dln_rw <- update(fit_dln_ar1, spatiotemporal = "rw")
  sanity(fit_dln_rw)
  structure(fit_dln_rw, data_sources = data_sources) |> saveRDS(file.path(fit_dir, "dogfish-dln-rw.rds"))

  # fit_dgg_ar1 <- update(fit_dln_ar1, family = delta_gengamma(type = "poisson-link"))
  # sanity(fit_dgg_ar1) # failed, Q estimation and ln_phi
  # fit_dgg_ar1 |> saveRDS(file.path(fit_dir, "dogfish-dgg-ar1.rds"))

  fit_dgg_rw <- update(fit_dln_ar1,
    family = delta_gengamma(type = "poisson-link"),
    spatiotemporal = "rw"
  )
  sanity(fit_dgg_rw) # gengamma Q ~ -0.57
  structure(fit_dgg_rw, data_sources = data_sources) |> saveRDS(file.path(fit_dir, "dogfish-dgg-rw.rds"))

  # Include tweedie so we can have a single linear predictor test
  # @todo, could be worth it to include an HBLL example
  fit_tw_ar1 <- update(fit_dln_ar1,
    family = tweedie(link = "log"),
    spatial = "on", # need to restate because delta model provides vector of length 2
    spatiotemporal = "ar1" # need to restate because delta model provides vector of length 2)
  )
  sanity(fit_tw_ar1)
  structure(fit_tw_ar1, data_sources = data_sources) |> saveRDS(file.path(fit_dir, "dogfish-tw-ar1.rds"))
}

#' #### Model comparison {#model-comparison}
#'
#' AIC compares the candidates fitted to the same data.
#' The delta-gengamma AR1 model failed its `sanity()` checks (Q and `ln_phi`), so it is not included.

#+
#| results: markup
fit_dln_ar1 <- readRDS(file.path(fit_dir, "dogfish-dln-ar1.rds"))
fit_dln_rw <- readRDS(file.path(fit_dir, "dogfish-dln-rw.rds"))
fit_dgg_rw <- readRDS(file.path(fit_dir, "dogfish-dgg-rw.rds"))
fit_tw_ar1 <- readRDS(file.path(fit_dir, "dogfish-tw-ar1.rds"))

AIC(fit_dln_ar1, fit_dln_rw, fit_dgg_rw, fit_tw_ar1) |>
  arrange(AIC) |>
  mutate(dAIC = AIC - min(AIC))

#' The rest of this document, and 03, use the delta-lognormal AR1 model.
#' It is chosen for the demo because its spatial field did not collapse,
#' so we can look at the spatial random fields plot below.

#+
#| results: markup
# Temporary load models so I don't have to run above model fits to look at diagnostics
# fit <- readRDS(file.path(fit_dir, "dogfish-tweedie.rds"))
# fit <- readRDS(file.path(fit_dir, "dogfish-dgg-rw.rds"))
fit <- readRDS(file.path(fit_dir, "dogfish-dln-ar1.rds")) # use this model for the demo script because the spatial field did NOT collapse
fit

#' ### Model diagnostics {#diagnostics}
#'
#' In progress - looking forward to the ICES working group paper on diagnostics
#'
#' #### Residuals {#residuals}
#'
#' Residuals are simulation-based (DHARMa), computed on the combined response.
#' This checks zeros and both delta components together,
#' and works the same way for single-predictor families such as Tweedie.
#+
s <- simulate(fit, nsim = 300, type = "mle-mvn")
r <- dharma_residuals(s, fit, return_DHARMa = TRUE)
plot(r)

DHARMa::plotResiduals(r, form = dog$log_depth, xlab = "log(depth)")
DHARMa::plotResiduals(r, form = dog$bottom_temp, xlab = "Bottom temperature")

# qnorm() puts the uniform DHARMa residuals on a normal scale centred on 0
# (clamped to avoid Inf when an observation is beyond all simulations)
dog$resid <- qnorm(pmin(pmax(r$scaledResiduals, 1 / 1000), 1 - 1 / 1000))

# @question - not sure how useful this is
ggplot(dog, aes(X, Y, colour = resid)) +
  facet_wrap(~ year) +
  geom_point(size = 0.8) +
  coord_fixed() +
  scale_colour_gradient2() +
  ggtitle("Spatial residuals")

#' #### Response surface {#response-surface}
#'
#' Predicted density across the observed ranges of depth and bottom temperature,
#' from the fixed effects only (no spatial or spatiotemporal fields) and with no offset.
#' This shows the fixed effects relationships that would drive projections in 03.
#+
depth_seq <- seq(min(dog$log_depth), max(dog$log_depth), length.out = 100)
temp_seq <- seq(min(dog$bottom_temp), max(dog$bottom_temp), length.out = 100)

# X, Y, year are required columns but don't affect est below - re_form/re_form_iid
# = NA drop the spatial and spatiotemporal fields, and the fixed-effect formula
# doesn't use X, Y, or year, so any in-range values here give the same result
full_grid <- expand.grid(log_depth = depth_seq, bottom_temp = temp_seq) |>
  mutate(
    log_depth_scaled = (log_depth - mean(fit$data$log_depth)) / sd(fit$data$log_depth),
    bottom_temp_scaled = (bottom_temp - mean(fit$data$bottom_temp)) / sd(fit$data$bottom_temp),
    X = median(dog$X), Y = median(dog$Y), year = min(dog$year)
  )

full_grid$est <- predict(
  fit,
  newdata = full_grid,
  type = "response",
  re_form = NA, # fixed effects only
  re_form_iid = NA, # no random intercepts so this doesn't matter
  offset = rep(0, nrow(full_grid))
)$est

ggplot(full_grid, aes(log_depth, bottom_temp)) +
  geom_raster(aes(fill = est)) +
  geom_contour(aes(z = est), colour = "grey20", alpha = 0.3) +
  scale_fill_viridis_c() +
  labs(fill = "catch_weight", title = "Full (combined) model response surface")

#' ### Predictions for the fitted years {#map-predictions}
#'
#' The prediction grid is built here, rather than in 01, because it depends on the model:
#' * covariates must be scaled with the fit's means and SDs,
#' * any factor in the model (e.g. survey, vessel, season) needs a column fixed at one of the fit's levels.
#' The level of a factor determines what the predictions mean,
#' e.g. density as caught by survey X in season Y.
#'
#' Grid cells are kept only where every covariate used in the model is available,
#' so blank/grey cells in the maps are cells with missing covariate data, not zero density.
#' These maps are a visual check that predictions, and the gaps, are where they should be.

#+
#| label: predict
#| code-fold: show
historical_years <- min(dog$year):max(dog$year)

# The model has no region term, so cell x year is enough here; 03 adds the
# survey grid's regions and cell areas for the indicators.
prediction_grid <- grid_covariates |>
  filter(year %in% historical_years) |>
  mutate(
    # Factors in the model (e.g., survey, vessel, gear, season, ...) need a column here too.
    # Fix each at one level, and use the fit's levels so they match the model.
    # The levels you choose set what the predictions mean,
    # e.g. density as caught by survey X in season Y.
    # vessel = factor("<vessel>", levels = levels(fit$data$vessel)), # example of including vessel
    # season = factor("Summer", levels = levels(fit$data$season)), # example of including season
    log_depth_scaled = (log_depth - mean(fit$data$log_depth)) / sd(fit$data$log_depth), # the covariates are scaled with the fit's means/SDs
    bottom_temp_scaled = (bottom_temp - mean(fit$data$bottom_temp)) / sd(fit$data$bottom_temp)
  ) |>
  tidyr::drop_na(any_of(unlist(purrr::map(fit$formula, all.vars)))) # rows are dropped only where a covariate the model uses is missing

predictions <- predict(
  fit,
  newdata = prediction_grid,
  type = "response",
  offset = 0
)

# Tiles are drawn at each cell's X/Y. Cells clipped by the coast or depth limit
# have off-centre X/Y, so map edges are slightly ragged; fine for a visual check.
pred_map <- ggplot(predictions, aes(X, Y)) +
  coord_fixed() +
  labs(x = NULL, y = NULL)

pred_map +
  geom_tile(aes(fill = est), width = 2, height = 2) +
  scale_fill_viridis_c(trans = "log10") +
  facet_wrap(~year) +
  ggtitle("Predicted distribution of Pacific Spiny Dogfish (WCVI)")
# ggtitle("Predicted distribution") # TODO add species name

#' The random fields are on the link scale and show what the covariates do not explain.
#' The spatial field (omega) is persistent "hot spots" that are the same every year;
#' the spatiotemporal fields (epsilon) are year-specific departures, shown for the last six years.
#' With `collapse_spatial_variance = TRUE`, a field whose variance is estimated near zero is dropped,
#' so only the components that kept a field are plotted.

#+
pred_map +
  predictions |>
  filter(year == max(year)) |> # omega is constant, so only one year needed
  tidyr::pivot_longer(matches("^omega_s"), names_to = "component") +
  geom_tile(aes(fill = value), width = 2, height = 2) +
  scale_fill_gradient2() +
  facet_wrap(~component) +
  ggtitle("Spatial random field (link scale)")

pred_map +
  predictions |>
  # filter(year %in% seq(min(historical_years), max(historical_years), by = 4)) |>
  filter(year %in% (max(historical_years)-6):max(historical_years)) |>
  tidyr::pivot_longer(matches("^epsilon_st"), names_to = "component") +
  geom_tile(aes(fill = value), width = 2, height = 2) +
  scale_fill_gradient2() +
  facet_grid(component ~ year) +
  ggtitle("Spatiotemporal random fields (link scale)")

#' ### Next: forecasting {#forecasting}
#'
#' Forecasts are made in [03](03-get-shift-indicators.R),
#' which builds the prediction grid for the forecast years from the same `grid` and `grid_covariates`,
#' scaled with the same means and SDs from `fit$data`.
#'
#' ### Open questions {#open-questions}
#'
#' * Should forecast diagnostics (e.g. leave-future-out cross-validation) live here or their own script? Leaning towards separate script
