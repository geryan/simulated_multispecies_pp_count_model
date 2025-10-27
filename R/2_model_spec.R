#source("R/1_sim_data.R")

library("greta")

# augment the data with integration (background) points

# randomly assigned, to start with
n_bg <- 200
bg_data_sample_cells <- sample(
  x = not_na_idx,
  size = n_bg
)

total_area <- sum(terra::cellSize(r[[1]])[not_na_idx])

bg_data <- tibble(
  type = "bg",
  cell = bg_data_sample_cells,
  data_value = 0,
  area = total_area / n_bg,
  bias = terra::extract(bias_corr, cell)[[1]],
  terra::extract(r, bg_data_sample_cells)
) |>
  expand_grid(
    species = 1:3
  ) |>
  relocate(
    species,
    .after = type
  )

augmented_data <- all_data |>
  mutate(
    area = 1,
    .after = data_value
  ) |>
  bind_rows(
    bg_data
  ) |>
  mutate(
    n = row_number(),
    .after = species
  )

# get covariate values
x <- augmented_data |>
  select(
    all_of(target_covariate_names)
  ) |>
  as.matrix() |>
  as_data()

# get bias values
z <- augmented_data |>
  select(
    bias
  ) |>
  as.matrix() |>
  as_data()


# number of cells in analysis data per Fithian model (not in raster)
n_pixel <- nrow(x)

# numbers of covariates in use
n_cov_abund <- ncol(x)
n_cov_bias <- ncol(z)

# number of species
n_species <- length(unique(augmented_data$species))

########### priors

# define parameters with normal priors, matching the ridge regression setup in
# multispeciesPP defaults
# originals
penalty.l2.intercept <- 1e-4
penalty.l2.sdm <- penalty.l2.bias <- 0.1

# trying others
#penalty.l2.intercept <- 1e-2
# penalty.l2.sdm <- penalty.l2.bias <- 100

intercept_sd <- sqrt(1 / penalty.l2.intercept)
beta_sd <- sqrt(1 / penalty.l2.sdm)

# delta_sd <- sqrt(1 / penalty.l2.bias)
# delta <- normal(0, delta_sd, dim = c(n_cov_bias), truncation = c(0, Inf)) # constrain to be positive
#
# # intercept and shared slope for selection bias
# gamma <- normal(0, intercept_sd, dim = n_species)

# intercept and slopes for abundance rate
alpha <- normal(0, intercept_sd, dim = n_species)
beta <- normal(0, beta_sd, dim = c(n_cov_abund, n_species))

# informative priors on gamma and delta so exp(log_bias), i.e., bias,
# has range around (0, 1) for z in (0, 1)
# these work really well
# delta_sd <- 0.3
# gamma_sd <- 0.1

delta_sd <- 0.5
gamma_sd <- 0.5


gamma <- normal(0, gamma_sd, dim = n_species)
delta <- normal(0, delta_sd, dim = c(n_cov_bias), truncation = c(0, Inf))

# log rates across all sites
# larval habitat based on env covariates
log_lambda_larval_habitat <- sweep(x %*% beta, 2, alpha, FUN = "+")
# log_lambda_larval_habitat <- sweep(zeros(n_pixel, n_species), 2, alpha, FUN = "+")


# offset from calculated gambiae adult survival given habitat
#log_lambda_adults <- log_offset
log_lambda_adults <- rep(0, times = 1) |>
  as_data()

# combine larval habitat and adult life cycle offset
#log_lambda <- sweep(log_lambda_larval_habitat, 1, log_lambda_adults, "+")

log_lambda <- log_lambda_larval_habitat

# can easily replace this model with something more interesting, like a low-rank
# GP on covariate space or something mechanistic

# bias across pixels (shared coefficient) and species (different intercepts)
log_bias_coef <- sweep(zeros(n_pixel, n_species), 1, log(z) %*% delta, FUN = "+")
# log_bias_coef <- zeros(n_pixel, n_species)
log_bias <- sweep(log_bias_coef, 2, gamma, FUN = "+")

# rates across all sites and species
lambda <- exp(log_lambda)

# offset stuff
bias <- exp(log_bias)


########## indices
# count data index

count_data_loc_sp_idx <- augmented_data |>
  filter(type == "count") |>
  select(
    location_id = n,
    species_id = species,
  ) |>
  as.matrix()


# pa index
pa_data_loc_sp_idx <- augmented_data |>
  filter(type == "pa") |>
  select(
    location_id = n,
    species_id = species,
  ) |>
  as.matrix()

# po / bg index
pobg_data_loc_sp_idx <- augmented_data |>
  filter(type %in% c("po", "bg")) |>
  select(
    location_id = n,
    species_id = species,
  ) |>
  as.matrix()

##### likelihood

######################

#### count data likelihood

log_lambda_obs_count <- log_lambda[count_data_loc_sp_idx] #+
#sampling_re[count_data_index$sampling_method_id]

count_data_response <- augmented_data |>
  filter(type == "count") |>
  pull(data_value) |>
  as_data()

distribution(count_data_response) <- poisson(exp(log_lambda_obs_count))

#### PA likelihood

log_lambda_obs_pa <-log_lambda[pa_data_loc_sp_idx] #+
#sampling_re[pa_data_index$sampling_method_id]

pa_data_response <- augmented_data |>
  filter(type == "pa") |>
  pull(data_value) |>
  as_data()

distribution(pa_data_response) <- bernoulli(icloglog(log_lambda_obs_pa))


#### PO likelihood

#area_po <- 1 # very small

# get weights from either set as 1 for po or weight from k-means clustering for bg
area_pobg <- augmented_data |>
  filter(type %in% c("po", "bg")) |>
  pull(area) |>
  as_data()


po_data_response <- augmented_data |>
  filter(type %in% c("po", "bg")) |>
  pull(data_value) |>
  as_data()

log_bias_obs_pobg <- log_bias[pobg_data_loc_sp_idx]

log_lambda_obs_pobg <- log_lambda[pobg_data_loc_sp_idx]

distribution(po_data_response) <- poisson(
  exp(
    log_lambda_obs_pobg +
      log_bias_obs_pobg +
      log(area_pobg)
  )
)


## model

m <- model(alpha, beta, gamma, delta)
plot(m)
