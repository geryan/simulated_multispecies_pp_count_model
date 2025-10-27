# source("R/1_sim_data.R")
# source("R/2_model_spec.R")

# check and fit model


library(bayesplot)
library(ggplot2)
sdmtools::source_R(path = "R/functions/")


############
# prior predictive checks
############

# prepare data - it's in greta format so get it out

# convert list to vectors / matrices
po_dat <- po_data_response |>
  as.numeric()
pa_dat <- pa_data_response |>
  as.numeric()
count_dat <- count_data_response |>
  as.numeric()

# make list for passing to checks
dat <- list(
  pa_dat = pa_dat,
  po_dat = po_dat,
  count_dat = count_dat
)

# simulate data from prior
prior_preds_calc <- calculate(
  po_data_response,
  pa_data_response,
  count_data_response,
  nsim = 100
)

# convert into matrices
po_pred_prior <- prior_preds_calc$po_data_response[,,1] |>
  as.matrix()
pa_pred_prior <- prior_preds_calc$pa_data_response[,,1] |>
  as.matrix()
count_pred_prior <- prior_preds_calc$count_data_response[,,1] |>
  as.matrix()

# make list for passing to checks
preds_prior <- list(
  po_pred = po_pred_prior |>
    as.matrix(),
  pa_pred = pa_pred_prior |>
    as.matrix(),
  count_pred = count_pred_prior |>
    as.matrix()
)

# pass data to checks
predictive_checks(
  preds = preds_prior,
  dat = dat,
  output_prefix = "outputs/figures/ppc_sim/sim_prior"
)





###################
# fit model
###################



n_burnin <- 2000
n_samples <- 1000
n_chains <- 50

optim <- opt(m)
optim$par

# initialising on optimum drops initial % bad samples
init_vals <- inits_from_opt(
  optim,
  n_chains = n_chains
)

draws <- greta::mcmc(
  m,
  warmup = n_burnin,
  n_samples = n_samples,
  chains = n_chains,
  initial_values = init_vals,
  #sampler = adaptive_hmc(diag_sd = 1)
)

coda::gelman.diag(draws, autoburnin = FALSE)

unlist(init_vals[[1]])
summary(draws)$statistics[, "Mean"]

mcmc_trace(
  x = draws,
  regex_pars = "alpha"
)

mcmc_trace(
  x = draws,
  regex_pars = c("delta", "gamma")
)


############
# posterior predictive checks
############

# simulate data from posterior
posterior_calc <- calculate(
  po_data_response,
  pa_data_response,
  count_data_response,
  values = draws,
  nsim = 100
)

# convert into matrices
po_pred_post <- posterior_calc$po_data_response[,,1] |>
  as.matrix()
pa_pred_post <- posterior_calc$pa_data_response[,,1] |>
  as.matrix()
count_pred_post <- posterior_calc$count_data_response[,,1] |>
  as.matrix()

# make list for passing to checks
preds_posterior <- list(
  po_pred = po_pred_post |>
    as.matrix(),
  pa_pred = pa_pred_post |>
    as.matrix(),
  count_pred = count_pred_post |>
    as.matrix()
)

# pass data to checks
predictive_checks(
  preds = preds_posterior,
  dat = dat,
  output_prefix = "outputs/figures/ppc_sim/sim_posterior"
)

