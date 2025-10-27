# simulate data

library(terra)
library(sdmtools)
library(dplyr)
library(tidyr)
library(purrr)

set.seed(1066)

# raster of covariate values
va_multispecies_sdm_dir <- "~/Dropbox/github/va_multispecies_sdm"
# va_multispecies_sdm_dir <- "~/Documents/tki_work/vector_atlas/va_multispecies_sdm"
covariate_fpath <- file.path(va_multispecies_sdm_dir,
                             "data/raster/static_vars_agg_mech_nonzero_dist_from_sea.tif")
covariate_rast <- rast(covariate_fpath)


target_covariate_names <-  c(
  #ag_microclim,
  #research_tt_by_country,
  #"arid",
  # built_volume,
  # cropland,
  "elevation",
  "evi_mean", # correlates with pressure_mean rainfall_mean and solrad_mean
  "footprint", # correlates with built_volume and cropland
  #"lst_day_mean"#,
  "lst_night_mean",
  # # pressure_mean,
  # # rainfall_mean,
  "soil_clay",
  # # solrad_mean,
  # # surface_water, remove and replace with distance to surface water
  "tcb_mean"#, #, # strongly correlates with tcw
  # # tcw_mean,
  # windspeed_mean,
  #easting,
  #northing,
  #"distance_from_sea"
)

r <- covariate_rast[[target_covariate_names]]


# make up some coeffs for intercepts and slopes for three species
alphas <- c(0, -0.5, 0.5)

betas <- matrix(
  data = c(
    rnorm(6, 0, 0.1),
    rnorm(6, 0, 0.1),
    rnorm(6, 0, 0.1)
  ),
  ncol = 3
)

# simulate intensity surfaces for three species
simulate_intensity <- function(r, alpha, beta){
  exp(
    alpha +
      r[[1]] * beta[1] +
      r[[2]] * beta[2] +
      r[[3]] * beta[3] +
      r[[4]] * beta[4] +
      r[[5]] * beta[5] +
      r[[6]] * beta[6]
  )
}

sc1 <- simulate_intensity(r, alphas[1], betas[,1])
sc2 <- simulate_intensity(r, alphas[2], betas[,2])
sc3 <- simulate_intensity(r, alphas[3], betas[,3])

intensity_rast <- c(sc1, sc2, sc3) |>
  sdmtools::set_layer_names(layernames = c("sp1", "sp2", "sp3"))


# plot intensity
plot(intensity_rast)
intensity_rast

# plot as p 1 or more
inverse_cloglog <-function(loglambda){
  1 - exp(-exp(loglambda))
}

plot(inverse_cloglog(log(intensity_rast)))

# and plot together
plot(
  c(
    intensity_rast,
    inverse_cloglog(log(intensity_rast))
  )
)


# simulate bias
# get bias correlate from distance from taveltime
bias_corr <- covariate_rast[["research_tt_by_country"]] |>
  sdmtools::set_layer_names(layernames = "bias")

# just scale it directly with the layer
gammas <- c(-0.01, 0, 0.01)
delta_true <- 0.99

# log bias
spp_log_bias <- delta_true*log(bias_corr) + gammas

# effective bias
spp_eff_bias <- exp(spp_log_bias)  |>
  sdmtools::set_layer_names(layernames = c("sp1", "sp2", "sp3"))
plot(spp_eff_bias)


n_count <- 200
n_pa <- 200
n_po <- 300

# sample data, biasing collections of count and pa data
not_na_idx <- which(!is.na(values(r[[1]])))

sample_bias <- terra::extract(bias_corr, not_na_idx)[[1]]

count_data_sample_cells <- sample(
  x = not_na_idx,
  size = n_count,
  prob = sample_bias
)

count_data <- tibble(
  type = "count",
  cell = count_data_sample_cells,
  terra::extract(intensity_rast, count_data_sample_cells),
  terra::extract(r, count_data_sample_cells)
) |>
  pivot_longer(
    cols = starts_with("sp"),
    names_to = "species",
    names_prefix = "sp",
    values_to = "intensity"
  ) |>
  mutate(
    species = as.numeric(species),
    data_value = rpois(n(), intensity)
  ) |>
  relocate(
    species,
    data_value,
    .after = type
  ) |>
  select(
    -intensity
  )

pa_data_sample_cells <- sample(
  x = not_na_idx,
  size = n_pa,
  prob = sample_bias
)

pa_data <- tibble(
  type = "pa",
  cell = pa_data_sample_cells,
  terra::extract(intensity_rast, pa_data_sample_cells),
  terra::extract(r, pa_data_sample_cells)
) |>
  pivot_longer(
    cols = starts_with("sp"),
    names_to = "species",
    names_prefix = "sp",
    values_to = "intensity"
  ) |>
  mutate(
    species = as.numeric(species),
    data_value = rbinom(
      n = n(),
      size = 1,
      p = inverse_cloglog(log(intensity))
    )
  ) |>
  relocate(
    species,
    data_value,
    .after = type
  ) |>
  select(
    -intensity
  )

# for presence only, just sample locations proportionally to the product of
# intensity and bias for that species

spp_bias_intensity <- exp(spp_log_bias + log(intensity_rast))

po_data_sample_cells_sp1 <- sample(
  x = not_na_idx,
  size = n_po,
  prob = values(spp_bias_intensity[[1]])[not_na_idx]
)
po_data_sample_cells_sp2 <- sample(
  x = not_na_idx,
  size = n_po,
  prob = values(spp_bias_intensity[[2]])[not_na_idx]
)
po_data_sample_cells_sp3 <- sample(
  x = not_na_idx,
  size = n_po,
  prob = values(spp_bias_intensity[[3]])[not_na_idx]
)

po_data <- tibble(
  type = "po",
  sp1 = po_data_sample_cells_sp1,
  sp2 = po_data_sample_cells_sp2,
  sp3 = po_data_sample_cells_sp3
) |>
  pivot_longer(
    cols = starts_with("sp"),
    names_to = "species",
    values_to = "cell",
    names_prefix = "sp"
  ) |>
  mutate(
    species = as.numeric(species),
    data_value = 1,
    terra::extract(r, cell)
  ) |>
  relocate(
    species,
    data_value,
    .after = type
  )
  
all_data <- bind_rows(
  count_data,
  pa_data,
  po_data
) |>
  mutate(
    bias = terra::extract(bias_corr, cell)[[1]],
    .after = cell
  )


table(
  all_data$data_value,
  all_data$species,
  all_data$type
)

table(
  all_data$species,
  all_data$type
)

