# Tests for simulation functions (R/simulate.R)

test_that("sim_ratiod generates valid data for negbin_negbin family", {
  sim <- sim_ratiod(
    n = 50,
    family = ratiod_negbin_negbin(),
    beta_num = c(2, 0.5),
    beta_denom = c(1.5, 0.3),
    sigma_re = 0.4,
    phi_num = 5,
    phi_denom = 4,
    n_groups = 5,
    seed = 123
  )

  expect_s3_class(sim, "ratiod_simdata")
  expect_equal(nrow(sim$data), 50)
  expect_true(all(c("y_num", "y_denom", "x1", "x2", "group") %in% names(sim$data)))

  # Check responses are valid counts

  expect_true(all(sim$data$y_num >= 0))
  expect_true(all(sim$data$y_num == floor(sim$data$y_num)))
  expect_true(all(sim$data$y_denom >= 1))
  expect_true(all(sim$data$y_denom == floor(sim$data$y_denom)))

  # Check true params stored
  expect_equal(sim$true_params$beta_num, c(2, 0.5))
  expect_equal(sim$true_params$beta_denom, c(1.5, 0.3))
  expect_equal(sim$true_params$sigma_re, 0.4)
  expect_equal(sim$true_params$phi_num, 5)
  expect_equal(sim$true_params$phi_denom, 4)
  expect_equal(length(sim$true_params$re), 5)
})

test_that("sim_ratiod generates valid data for binomial family", {
  sim <- sim_ratiod(
    n = 40,
    family = ratiod_binomial(),
    beta_num = c(-0.5, 1),
    sigma_re = 0.3,
    n_groups = 8,
    seed = 456
  )

  expect_s3_class(sim, "ratiod_simdata")
  expect_equal(nrow(sim$data), 40)

  # Check binomial responses are valid
  expect_true(all(sim$data$y_num >= 0))
  expect_true(all(sim$data$y_num <= sim$data$y_denom))
  expect_true(all(sim$data$y_denom > 0))
})

test_that("sim_ratiod generates valid data for poisson_gamma family", {
  sim <- sim_ratiod(
    n = 60,
    family = ratiod_poisson_gamma(),
    beta_num = c(2, 0.3),
    beta_denom = c(1, 0.2),
    sigma_re = 0.5,
    phi_denom = 3,
    n_groups = 6,
    seed = 789
  )

  expect_s3_class(sim, "ratiod_simdata")
  expect_equal(nrow(sim$data), 60)

  # Numerator: Poisson counts
  expect_true(all(sim$data$y_num >= 0))
  expect_true(all(sim$data$y_num == floor(sim$data$y_num)))

  # Denominator: positive continuous (Gamma)
  expect_true(all(sim$data$y_denom > 0))
})

test_that("sim_ratiod generates valid data for negbin_gamma family", {
  sim <- sim_ratiod(
    n = 60,
    family = ratiod_negbin_gamma(),
    beta_num = c(2, 0.3),
    beta_denom = c(1, 0.2),
    sigma_re = 0.5,
    phi_num = 5,
    phi_denom = 3,
    n_groups = 6,
    seed = 321
  )

  expect_s3_class(sim, "ratiod_simdata")
  expect_equal(nrow(sim$data), 60)

  # Numerator: integer counts (NegBin)
  expect_true(all(sim$data$y_num >= 0))
  expect_true(all(sim$data$y_num == floor(sim$data$y_num)))

  # Denominator: positive continuous (Gamma)
  expect_true(all(sim$data$y_denom > 0))

  # True params stored
  expect_equal(sim$true_params$phi_num, 5)
  expect_equal(sim$true_params$phi_denom, 3)
})

test_that("sim_ratiod uses default coefficients when not specified", {
  sim <- sim_ratiod(
    n = 30,
    family = ratiod_negbin_negbin(),
    n_groups = 5,
    seed = 111
  )

  # Should use defaults
  expect_equal(sim$true_params$beta_num, c(2, 0.3))
  expect_equal(sim$true_params$beta_denom, c(1.5, 0.2))
  expect_equal(sim$true_params$sigma_re, 0.5)
})

test_that("sim_ratiod handles balanced groups with n_per_group", {
  sim <- sim_ratiod(
    n = 100,  # will be adjusted to 50
    family = ratiod_negbin_negbin(),
    n_groups = 10,
    n_per_group = 5,
    seed = 222
  )

  # Check balanced groups
  expect_equal(nrow(sim$data), 50)
  group_counts <- table(sim$data$group)
  expect_true(all(group_counts == 5))
})

test_that("sim_ratiod print method works", {
  sim <- sim_ratiod(
    n = 20,
    family = ratiod_poisson_gamma(),
    n_groups = 4,
    seed = 333
  )

  # Capture print output
  output <- capture.output(print(sim))
  expect_true(any(grepl("Simulated tulpaRatio data", output)))
  expect_true(any(grepl("Family:", output)))
  expect_true(any(grepl("Observations:", output)))
  expect_true(any(grepl("Groups:", output)))
  expect_true(any(grepl("True parameters:", output)))
})

test_that("sim_ratiod reproducibility with seed",
 {
  sim1 <- sim_ratiod(n = 30, family = ratiod_negbin_negbin(), seed = 12345)
  sim2 <- sim_ratiod(n = 30, family = ratiod_negbin_negbin(), seed = 12345)

  expect_equal(sim1$data$y_num, sim2$data$y_num)
  expect_equal(sim1$data$y_denom, sim2$data$y_denom)
  expect_equal(sim1$true_params$re, sim2$true_params$re)
})

test_that("sim_ratiod_sbc generates multiple datasets", {
  sims <- sim_ratiod_sbc(
    n_sims = 5,
    n = 30,
    family = ratiod_negbin_negbin(),
    n_groups = 4,
    seed = 444
  )

  expect_s3_class(sims, "ratiod_sbc_sims")
  expect_equal(length(sims), 5)
  expect_equal(attr(sims, "n_sims"), 5)

  # Each element should be a ratiod_simdata
  for (sim in sims) {
    expect_s3_class(sim, "ratiod_simdata")
    expect_equal(nrow(sim$data), 30)
    expect_equal(sim$n_groups, 4)
  }

  # Each simulation should have different true params (drawn from prior)
  beta1 <- sims[[1]]$true_params$beta_num
  beta2 <- sims[[2]]$true_params$beta_num
  expect_false(all(beta1 == beta2))
})

test_that("sim_ratiod_sbc print method works", {
  sims <- sim_ratiod_sbc(
    n_sims = 3,
    n = 20,
    family = ratiod_binomial(),
    n_groups = 3,
    seed = 555
  )

  output <- capture.output(print(sims))
  expect_true(any(grepl("tulpaRatio SBC simulations", output)))
  expect_true(any(grepl("Simulations:", output)))
  expect_true(any(grepl("Family:", output)))
})

test_that("sim_ratiod generates valid data", {
  skip_on_cran()

  # Test with default parameters
  data <- sim_ratiod(
    n = 50,
    family = ratiod_negbin_negbin()
  )

  expect_s3_class(data, "ratiod_simdata")
  expect_true("data" %in% names(data))
  expect_equal(nrow(data$data), 50)
})

test_that("sim_ratiod works with random effects", {
  skip_on_cran()

  data <- sim_ratiod(
    n = 60,
    n_groups = 6,
    family = ratiod_negbin_negbin()
  )

  expect_s3_class(data, "ratiod_simdata")
  expect_true("group" %in% names(data$data) || "site" %in% names(data$data))
})

test_that("a family without a denominator process reports no denominator coefficients", {
  for (family in list(ratiod_binomial(), ratiod_beta_binomial(),
                      ratiod_poisson(), ratiod_negbin())) {
    expect_error(sim_ratiod(n = 20, family = family, beta_denom = c(1, 1)),
                 "`beta_denom` belongs to a family with a denominator process")
    sim <- sim_ratiod(n = 20, family = family, seed = 1)
    expect_null(sim$true_params$beta_denom)
    expect_named(coef(sim), c("num:(Intercept)", "num:x1"))

    sbc <- sim_ratiod_sbc(n_sims = 2, n = 20, family = family, seed = 1)
    expect_named(coef(sbc[[1]]), c("num:(Intercept)", "num:x1"))
  }
  sim <- sim_ratiod(n = 20, family = ratiod_negbin_negbin(), seed = 1)
  expect_named(coef(sim), c("num:(Intercept)", "num:x1",
                            "denom:(Intercept)", "denom:x1"))
})

test_that("sim_ratiod simulates every inflated family", {
  families <- list(
    ratiod_zi_poisson(), ratiod_zi_negbin(), ratiod_hurdle_poisson(),
    ratiod_hurdle_negbin(), ratiod_zi_binomial(), ratiod_hurdle_binomial(),
    ratiod_oi_binomial(), ratiod_zoi_binomial()
  )
  for (family in families) {
    sim <- sim_ratiod(n = 200, family = family, seed = 7)
    d <- as.data.frame(sim)
    expect_equal(nrow(d), 200L, info = family$name)
    expect_true(all(is.finite(d$y_num) & d$y_num >= 0 & d$y_num == floor(d$y_num)),
                info = family$name)
    if (identical(family$denominator$distribution, "fixed")) {
      expect_true(all(d$y_num <= d$y_denom), info = family$name)
    }
    has_zi <- !identical(family$zi_type, "one_inflated")
    expect_identical(is.null(sim$true_params$beta_zi), !has_zi, info = family$name)
    expect_identical(is.null(sim$true_params$beta_oi), !isTRUE(family$one_inflated),
                     info = family$name)
    expect_true(any(grepl("beta_(zi|oi):", capture.output(print(sim)))),
                info = family$name)

    sbc <- sim_ratiod_sbc(n_sims = 2, n = 30, family = family, seed = 7)
    expect_s3_class(sbc[[1]], "ratiod_simdata")
    expect_named(coef(sbc[[1]]), names(coef(sim)))
  }
})

test_that("sim_ratiod inflates at the probabilities its coefficients give", {
  n <- 20000
  share <- function(family, value = 0, ...) {
    d <- as.data.frame(sim_ratiod(n = n, family = family, sigma_re = 0,
                                  n_groups = 2, seed = 8, ...))
    mean(d$y_num == if (identical(value, "trials")) d$y_denom else value)
  }

  # Poisson mean e: P(0) = pi + (1 - pi) exp(-e)
  expect_equal(share(ratiod_zi_poisson(), beta_num = c(1, 0), beta_zi = qlogis(0.3)),
               0.3 + 0.7 * exp(-exp(1)), tolerance = 0.02)
  # A hurdle's coefficient is the probability of a positive count
  expect_equal(share(ratiod_hurdle_poisson(), beta_num = c(1, 0), beta_zi = qlogis(0.7)),
               0.3, tolerance = 0.02)
  expect_equal(share(ratiod_hurdle_negbin(), beta_num = c(-3, 0), beta_zi = qlogis(0.7)),
               0.3, tolerance = 0.02)
  expect_equal(share(ratiod_zi_binomial(link_zi = "probit"), beta_num = c(3, 0),
                     beta_zi = qnorm(0.25)), 0.25, tolerance = 0.02)
  expect_equal(share(ratiod_oi_binomial(), "trials", beta_num = c(-3, 0),
                     beta_oi = qlogis(0.15)), 0.15, tolerance = 0.02)
  expect_equal(share(ratiod_zoi_binomial(), "trials", beta_num = c(0, 0),
                     beta_zi = qlogis(0.4), beta_oi = qlogis(0.5)),
               0.6 * 0.5, tolerance = 0.02)

  # Defaults: 20% structural zeros, 80% positive under a hurdle, 10% ones
  expect_equal(sim_ratiod(n = 10, family = ratiod_zoi_binomial(), seed = 1)$true_params[
                 c("beta_zi", "beta_oi")],
               list(beta_zi = c("(Intercept)_zi" = qlogis(0.2)),
                    beta_oi = c("(Intercept)_oi" = qlogis(0.1))))
  expect_equal(unname(sim_ratiod(n = 10, family = ratiod_hurdle_poisson(),
                                 seed = 1)$true_params$beta_zi), qlogis(0.8))
})

test_that("sim_ratiod builds the inflation design from the family's formula", {
  family <- ratiod_zi_poisson(zi_formula = ~ x1)
  sim <- sim_ratiod(n = 20000, family = family, beta_num = c(4, 0), sigma_re = 0,
                    beta_zi = c(-1, 2), seed = 9)
  d <- as.data.frame(sim)
  expect_named(sim$true_params$beta_zi, c("(Intercept)", "x1"))
  expect_equal(mean(d$y_num == 0), mean(plogis(-1 + 2 * d$x1)), tolerance = 0.02)
  expect_gt(cor(d$y_num == 0, d$x1), 0.4)

  expect_error(sim_ratiod(n = 20, family = family, beta_zi = 1),
               "`beta_zi` must hold 2 finite coefficients: \\(Intercept\\), x1")
  expect_error(sim_ratiod(n = 20, family = ratiod_zi_poisson(zi_formula = ~ depth)),
               "depth")
  expect_error(sim_ratiod(n = 20, family = ratiod_negbin_negbin(), beta_zi = 0),
               "no inflation")
  expect_error(sim_ratiod(n = 20, family = ratiod_zi_poisson(), beta_oi = 0),
               "no such inflation component")

  # A group factor keeps a column for every group, drawn or not
  grouped <- ratiod_zi_binomial(zi_formula = ~ 0 + group)
  sbc <- sim_ratiod_sbc(n_sims = 3, n = 6, family = grouped, n_groups = 5, seed = 2)
  expect_length(sbc[[1]]$true_params$beta_zi, 5L)
  expect_false(identical(sbc[[1]]$true_params$beta_zi, sbc[[2]]$true_params$beta_zi))
})

test_that("a seeded simulation of a family without inflation is unchanged by the inflation arguments", {
  set.seed(3)
  group <- sample(seq_len(10), 50, replace = TRUE)
  x1 <- rnorm(50)
  x2 <- rbinom(50, 1, 0.5)
  re <- rnorm(10, 0, 0.5)
  y_num <- rnbinom(50, mu = exp(2 + 0.3 * x1 + re[group]), size = 5)
  sim <- sim_ratiod(n = 50, family = ratiod_negbin_negbin(), seed = 3)
  expect_identical(as.numeric(sim$data$y_num), as.numeric(y_num))
})

test_that("the simulators refuse sizes that are not positive whole numbers", {
  size <- "must be a single positive whole number"
  for (bad in list(0, -1, 2.5, NA, Inf, c(5, 10), "5", numeric(0))) {
    expect_error(sim_ratiod(n = bad), paste("`n`", size), fixed = TRUE)
    expect_error(sim_ratiod(n = 10, n_groups = bad),
                 paste("`n_groups`", size), fixed = TRUE)
    expect_error(sim_ratiod(n_groups = 2, n_per_group = bad),
                 paste("`n_per_group`", size), fixed = TRUE)
    expect_error(sim_ratiod_sbc(n_sims = bad),
                 paste("`n_sims`", size), fixed = TRUE)
    expect_error(sim_ratiod_sbc(n_sims = 1, n = bad),
                 paste("`n`", size), fixed = TRUE)
    expect_error(sim_ratiod_sbc(n_sims = 1, n_groups = bad),
                 paste("`n_groups`", size), fixed = TRUE)
    expect_error(prior_predict(a | b ~ 1, ratiod_negbin_negbin(),
                               data.frame(a = 1:3, b = 1:3), n = bad),
                 paste("`n`", size), fixed = TRUE)
  }

  one <- sim_ratiod(n = 1, n_groups = 1, seed = 1)
  expect_identical(dim(as.data.frame(one)), c(1L, 5L))
  sims <- sim_ratiod_sbc(n_sims = 1, n = 1, n_groups = 1, seed = 1)
  expect_output(print(sims), "Observations per sim: 1")
})

test_that("every argument of the simulators is used", {
  for (f in list(sim_ratiod, sim_ratiod_sbc)) {
    expect_identical(setdiff(names(formals(f)), all.vars(body(f))), character(0))
  }
  expect_error(sim_ratiod(n = 10, formula = ~ x1), "unused argument")
  expect_error(sim_ratiod(n = 10, spatial = NULL), "unused argument")
})
