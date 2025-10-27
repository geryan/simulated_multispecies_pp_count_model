# source("R/1_sim_data.R")
# source("R/2_model_spec.R")
# source("R/3_model_fit_and_check.R")

# truth vs estimates

# plot truth top row
# prediction bottom row
# count
plot(
  c(
    intensity_rast,
    preds_rast_count
  ),
  nc = 3
)

# plot
plot(
  c(
    inverse_cloglog(log(intensity_rast)),
    preds_rast_pa #,
    # these two predictions should be the same but arent wtf
    #inverse_cloglog(log(preds_rast_count))
  ),
  nc = 3
)


quants <- summary(draws)$quantiles

betas
alphas
gammas

qt <- as_tibble(quants)
names(qt) <- c("q_2.5", "q_25", "q_50", "q_75", "q_97p5")

rns <- rownames(quants)

truth <- c(
  alphas,
  matrix(betas, ncol = 1) |>
    as.numeric(),
  gammas,
  delta_true
)
cbind(rownames(quants),
      truth,
      qt[, c(1, 5)])
