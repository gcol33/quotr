test_that("temporal_gp() takes the Matern smoothnesses with a closed form", {
  expect_error(temporal_gp("t", cov = "matern", nu = 1), "0.5, 1.5 or 2.5")
  expect_silent(temporal_gp("t", cov = "matern", nu = 0.5))
})

test_that("a period in the data's units is rescaled with the time values", {
  d <- data.frame(month = rep(1:36, 2))
  spec <- tulpaRatio:::validate_temporal_gp(
    temporal_gp("month", cov = "periodic", period = 12), d)
  info <- tulpaRatio:::prepare_temporal_for_hmc(spec, d, nrow(d))
  expect_equal(info$period, 12 / stats::sd(d$month))
  # One period apart in months is one period apart in the scaled times.
  tv <- info$time_values
  expect_equal(tv[13] - tv[1], info$period)
})

test_that("the kernel changes the fit", {
  skip_on_cran()
  set.seed(4)
  d <- data.frame(time = rep(1:15, each = 4), x = rnorm(60))
  d$n <- 20L
  d$y <- rbinom(60, d$n, plogis(0.3 * d$x + sin(d$time / 2)))
  ctrl <- list(iter = 200, warmup = 100, chains = 1, verbose = FALSE, seed = 9)
  sig <- vapply(c("exponential", "gaussian"), function(cv) {
    fit <- suppressWarnings(tratio(y | n ~ x, data = d, family = ratiod_binomial(),
                                   temporal = temporal_gp("time", cov = cv),
                                   control = ctrl))
    dr <- posterior::as_draws_df(fit$draws)
    mean(dr[[grep("phi_temporal", posterior::variables(dr), value = TRUE)[1]]])
  }, numeric(1))
  expect_false(isTRUE(all.equal(sig[[1]], sig[[2]])))
})
