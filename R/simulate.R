#' @importFrom stats rbinom rpois rgamma rexp terms
NULL

#' Simulate Data from Ratio Models
#'
#' @description
#' Generate a dataset from a ratio model with known parameters: one covariate
#' effect per process and a group effect shared by both. Useful for parameter
#' recovery and simulation-based calibration. [prior_predict()] simulates from
#' the prior on the design any model formula gives.
#'
#' @param n Number of observations to simulate.
#' @param family A tulpaRatio family object specifying the distributions.
#' @param beta_num True numerator coefficients: the intercept and the effect
#'   of `x1`, on the link scale. If NULL, `c(0, 0.5)` for a binomial or
#'   beta-binomial numerator and `c(2, 0.3)` otherwise.
#' @param beta_denom True denominator coefficients, in the same order. If
#'   NULL, `c(1.5, 0.2)`. Families whose denominator is a trial count or a
#'   known exposure have none, and a value given for one is an error.
#' @param sigma_re Standard deviation of random effects. Default 0.5.
#' @param phi_num Numerator dispersion: negative-binomial size, gamma shape,
#'   beta-binomial precision, or lognormal log-scale SD. Default 5.
#' @param phi_denom Denominator dispersion in the same parameterisation. Default 5.
#' @param n_groups Number of random effect groups. Default 10.
#' @param n_per_group Observations per group. If NULL, groups are unbalanced.
#' @param beta_zi,beta_oi Coefficients of the zero-inflation (or hurdle) and
#'   one-inflation probabilities of an inflated family, on the link scale of
#'   the probability and in the column order of the design its `zi_formula`
#'   or `oi_formula` gives on `x1`, `x2` and `group` (an intercept when the
#'   formula is `NULL`). If NULL, the intercept is set for 20% structural
#'   zeros (a hurdle family: 80% positive counts) and 10% structural ones,
#'   and every other coefficient is 0.
#' @param seed Random seed for reproducibility.
#'
#' @return An object of class `ratiod_simdata`. `as.data.frame()` returns the
#'   simulated observations (columns `y_num`, `y_denom`, `x1`, `x2`, `group`)
#'   and `coef()` the true fixed effects, named as `coef()` names the
#'   coefficients of a fit of `y_num | y_denom ~ x1`. The inflation
#'   coefficients of an inflated family are in `true_params$beta_zi` and
#'   `true_params$beta_oi`.
#'
#' @details
#' `x1` is standard normal and `x2` a fair coin flip; `X` holds the intercept
#' and `x1`, and `x2` enters only through an inflation formula that names it.
#' `re` is the group effect. The responses follow the family:
#'
#' For **negbin_negbin**:
#' - `y_num ~ NegBin(mu_num, phi_num)`
#' - `y_denom ~ NegBin(mu_denom, phi_denom)`
#' - `log(mu_num) = X %*% beta_num + re`
#' - `log(mu_denom) = X %*% beta_denom + re` (shared RE)
#'
#' For **binomial**:
#' - `y_num ~ Binomial(y_denom, p)`
#' - `logit(p) = X %*% beta + re`
#'
#' For **poisson_gamma**:
#' - `y_num ~ Poisson(mu_num)`
#' - `y_denom ~ Gamma(shape, rate)` where `rate = shape / mu_denom`
#'
#' For a **zero-inflated**, **hurdle** or **one-inflated** family the
#' numerator is drawn from its count or binomial distribution and the
#' inflation is applied to it: a structural zero with probability
#' `linkinv(X_zi %*% beta_zi)`, a hurdle whose positive counts (probability
#' `linkinv(X_zi %*% beta_zi)`) come from the zero-truncated distribution, a
#' structural one at the trial count with probability
#' `linkinv(X_oi %*% beta_oi)`.
#'
#' @examples
#' # Simulate CPUE-type data
#' sim <- sim_ratiod(
#'   n = 200,
#'   family = ratiod_poisson_gamma(),
#'   beta_num = c(2, 0.5),      # intercept + depth effect
#'   beta_denom = c(1, 0.2),    # effort model
#'   sigma_re = 0.3,
#'   n_groups = 20,
#'   seed = 123
#' )
#'
#' sim
#' df <- as.data.frame(sim)
#' head(df)
#' hist(df$y_num / df$y_denom, main = "Simulated ratios")
#'
#' # Simulate binomial proportion data
#' sim_binom <- sim_ratiod(
#'   n = 100,
#'   family = ratiod_binomial(),
#'   beta_num = c(-0.5, 1),     # logit-scale coefficients
#'   n_groups = 10,
#'   seed = 456
#' )
#'
#' # Simulate zero-inflated counts: 30% structural zeros
#' sim_zi <- sim_ratiod(
#'   n = 100,
#'   family = ratiod_zi_poisson(),
#'   beta_zi = qlogis(0.3),
#'   seed = 789
#' )
#' mean(as.data.frame(sim_zi)$y_num == 0)
#'
#' \donttest{
#' # Fit model to simulated data
#' fit <- tratio(
#'   y_num | y_denom ~ x1 + (1 | group),
#'   data = as.data.frame(sim),
#'   family = ratiod_poisson_gamma(),
#'   control = list(iter = 400, chains = 1, seed = 1)
#' )
#' cbind(true = coef(sim), estimate = coef(fit))
#' }
#'
#' @seealso [tratio()] for model fitting, [prior_predict()] for prior checks
#'
#' @export
sim_ratiod <- function(n = 100,
                       family = ratiod_negbin_negbin(),
                       beta_num = NULL,
                       beta_denom = NULL,
                       sigma_re = 0.5,
                       phi_num = 5,
                       phi_denom = 5,
                       n_groups = 10,
                       n_per_group = NULL,
                       seed = NULL,
                       beta_zi = NULL,
                       beta_oi = NULL) {

  n <- check_count(n, "`n`")
  n_groups <- check_count(n_groups, "`n_groups`")
  if (!is.null(n_per_group)) n_per_group <- check_count(n_per_group, "`n_per_group`")

  if (!is.null(seed)) set.seed(seed)

  spec <- MODEL_TYPES[[get_hmc_model_type(family)]]
  num_dist <- spec$distributions[["num"]]
  denom_dist <- spec$distributions[["denom"]]
  probability <- identical(spec$responses[["denom"]], "trials")
  linkinv_num <- pp_linkinv(family$numerator$link %||% "log")
  linkinv_denom <- pp_linkinv(family$denominator$link %||% "log")

  # Generate group assignments
  if (!is.null(n_per_group)) {
    if (n_per_group * n_groups != n) {
      n <- n_per_group * n_groups
      message(sprintf("Adjusted n to %d (n_groups * n_per_group)", n))
    }
    group <- rep(seq_len(n_groups), each = n_per_group)
  } else {
    group <- sample(seq_len(n_groups), n, replace = TRUE)
  }

  # Generate covariates
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.5)  # Binary covariate

  # Set default coefficients
  p_fixed <- 2  # intercept + x1

  if (is.null(beta_num)) {
    if (probability) {
      beta_num <- c(0, 0.5)  # logit scale
    } else {
      beta_num <- c(2, 0.3)  # log scale
    }
  }

  # Trial counts and a known exposure are data: those families have no
  # denominator process, so no denominator coefficients
  if (denom_dist == "fixed") {
    if (!is.null(beta_denom)) {
      stop("`beta_denom` belongs to a family with a denominator process; the ",
           "denominator of ", family$name, " is ",
           if (probability) "a trial count" else "a known exposure", ".",
           call. = FALSE)
    }
  } else if (is.null(beta_denom)) {
    beta_denom <- c(1.5, 0.2)  # log scale
  }

  # Build design matrix
  X <- cbind(1, x1)
  colnames(X) <- c("(Intercept)", "x1")

  # Generate random effects (shared between num and denom)
  re <- rnorm(n_groups, 0, sigma_re)

  inflation <- sim_inflation_design(family, x1, x2, group, n_groups)
  inflation_type <- inflation$type %||% "none"
  if (is.null(inflation)) {
    if (!is.null(beta_zi) || !is.null(beta_oi)) {
      stop("`beta_zi` and `beta_oi` belong to an inflated family; ",
           family$name, " has no inflation.", call. = FALSE)
    }
    prob <- NULL
  } else {
    beta_zi <- sim_inflation_coefficients(beta_zi, inflation$X_zi, "beta_zi",
                                          inflation$link_zi,
                                          if (inflation$hurdle) 0.8 else 0.2)
    beta_oi <- sim_inflation_coefficients(beta_oi, inflation$X_oi, "beta_oi",
                                          inflation$link_oi, 0.1)
    prob <- inflation_probabilities(inflation, beta_zi, beta_oi)
  }

  # Compute linear predictors
  eta_num <- as.numeric(X %*% beta_num) + re[group]

  if (!is.null(beta_denom)) {
    eta_denom <- as.numeric(X %*% beta_denom) + re[group]
  }

  mu_num <- linkinv_num(eta_num)
  if (probability) {
    y_denom <- sample(10:50, n, replace = TRUE)
    y_num <- pp_rnum(num_dist, inflation_type, mu_num, phi_num,
                     trials = y_denom, prob$zi, prob$oi)
  } else {
    y_num <- pp_rnum(num_dist, inflation_type, mu_num, phi_num,
                     pi_zi = prob$zi, pi_oi = prob$oi)
    if (denom_dist == "fixed") {
      y_denom <- rep(1, n)
    } else {
      mu_denom <- linkinv_denom(eta_denom)
      y_denom <- pp_rdist(denom_dist, mu_denom, phi_denom)
    }

    if (denom_dist == "neg_binomial_2") y_denom[y_denom == 0] <- 1
    if (denom_dist == "gamma") {
      minimum <- if (num_dist == "gamma") 0.001 else 0.01
      y_denom[y_denom < minimum] <- minimum
    }
    if (num_dist == "gamma") y_num[y_num < 0.001] <- 0.001
  }

  # Create data frame
  data <- data.frame(
    y_num = y_num,
    y_denom = y_denom,
    x1 = x1,
    x2 = x2,
    group = factor(group)
  )

  # Store true parameters
  true_params <- list(
    beta_num = beta_num,
    beta_denom = beta_denom,
    beta_zi = beta_zi,
    beta_oi = beta_oi,
    sigma_re = sigma_re,
    re = re
  )

  true_params$phi_num <- phi_num
  true_params$phi_denom <- phi_denom

  structure(
    list(
      data = data,
      true_params = true_params,
      family = family,
      n = n,
      n_groups = n_groups,
      seed = seed
    ),
    class = "ratiod_simdata"
  )
}


#' Inflation design of a simulated data set
#'
#' Builds the designs of the family's `zi_formula` and `oi_formula` on the
#' simulated covariates. `group` carries all `n_groups` levels, so the design
#' has the same columns whichever groups a draw happens to hold.
#'
#' @param family A `ratiod_family` object.
#' @param x1,x2,group Simulated covariates and group indices.
#' @param n_groups Number of groups.
#' @return `NULL` for a family without inflation; otherwise an
#'   `inflation_design()` with `hurdle`, whether the zero component is a
#'   hurdle.
#' @keywords internal
sim_inflation_design <- function(family, x1, x2, group, n_groups) {
  covariates <- data.frame(x1 = x1, x2 = x2,
                           group = factor(group, levels = seq_len(n_groups)))
  design <- inflation_design(family, covariates)
  if (is.null(design)) return(NULL)
  design$hurdle <- identical(family$zi_type, "hurdle")
  design
}


#' Inflation coefficients of a simulation
#'
#' @param beta Coefficients given, or `NULL` for the default: an intercept at
#'   `probability` and every other coefficient 0.
#' @param X Design of the inflation probability, or `NULL` when the family
#'   has none.
#' @param arg Argument name, for error messages.
#' @param link Link of the probability.
#' @param probability Default probability at the intercept.
#' @return Coefficient vector named by the columns of `X`, or `NULL`.
#' @keywords internal
sim_inflation_coefficients <- function(beta, X, arg, link, probability) {
  if (is.null(X)) {
    if (!is.null(beta)) {
      stop("`", arg, "` is given, but the family has no such inflation ",
           "component.", call. = FALSE)
    }
    return(NULL)
  }
  if (is.null(beta)) {
    intercept <- colnames(X) %in% paste0("(Intercept)", c("", "_zi", "_oi"))
    if (!any(intercept)) {
      stop("`", arg, "` is needed: the inflation formula has no intercept ",
           "to set a default probability on.", call. = FALSE)
    }
    beta <- ifelse(intercept, pp_linkfun(link)(probability), 0)
  }
  if (!is.numeric(beta) || length(beta) != ncol(X) || !all(is.finite(beta))) {
    stop(sprintf("`%s` must hold %d finite coefficient%s: %s", arg, ncol(X),
                 if (ncol(X) == 1L) "" else "s",
                 paste(colnames(X), collapse = ", ")), call. = FALSE)
  }
  stats::setNames(as.numeric(beta), colnames(X))
}


#' @rdname sim_ratiod
#' @param x A ratiod_simdata object
#' @param ... Ignored
#'
#' @export
print.ratiod_simdata <- function(x, ...) {
  cat_title("Simulated tulpaRatio data")

  cat("Family:", x$family$name, "\n")
  cat("Observations:", x$n, "\n")
  cat("Groups:", x$n_groups, "\n")
  if (!is.null(x$seed)) cat("Seed:", x$seed, "\n")
  cat("\n")

  cat("True parameters:\n")
  cat("  beta_num:", paste(round(x$true_params$beta_num, 3), collapse = ", "), "\n")
  if (!is.null(x$true_params$beta_denom)) {
    cat("  beta_denom:", paste(round(x$true_params$beta_denom, 3), collapse = ", "), "\n")
  }
  for (nm in c("beta_zi", "beta_oi")) {
    if (!is.null(x$true_params[[nm]])) {
      cat("  ", nm, ": ", paste(round(x$true_params[[nm]], 3), collapse = ", "),
          "\n", sep = "")
    }
  }
  cat("  sigma_re:", round(x$true_params$sigma_re, 3), "\n")

  if (!is.null(x$true_params$phi_num)) {
    cat("  phi_num:", round(x$true_params$phi_num, 3), "\n")
    cat("  phi_denom:", round(x$true_params$phi_denom, 3), "\n")
  }

  cat("\nData columns:", paste(names(x$data), collapse = ", "), "\n")

  invisible(x)
}


#' @rdname sim_ratiod
#' @param row.names,optional Ignored.
#' @export
as.data.frame.ratiod_simdata <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$data
}


#' @rdname sim_ratiod
#' @param object A `ratiod_simdata` object.
#' @export
coef.ratiod_simdata <- function(object, ...) {
  terms <- c("(Intercept)", "x1")
  tp <- object$true_params
  out <- stats::setNames(tp$beta_num, paste0("num:", terms))
  if (!is.null(tp$beta_denom)) {
    out <- c(out, stats::setNames(tp$beta_denom, paste0("denom:", terms)))
  }
  out
}


#' Simulate Datasets for Simulation-Based Calibration
#'
#' @description
#' Generate multiple simulated datasets for simulation-based calibration (SBC).
#' Each dataset is generated with parameters drawn from the prior.
#'
#' @param n_sims Number of simulations to run.
#' @param n Number of observations per simulation.
#' @param family A tulpaRatio family object.
#' @param priors Prior specification for parameter generation. The
#'   inflation coefficients of an inflated family are drawn from its `zi`
#'   component.
#' @param n_groups Number of random effect groups.
#' @param seed Random seed.
#'
#' @return A list of `ratiod_simdata` objects.
#'
#' @examples
#' # Parameters are drawn from the priors the fits below use
#' priors <- ratiod_priors(beta = prior_normal(0, 1),
#'                         sigma = prior_half_cauchy(0.5))
#' sims <- sim_ratiod_sbc(
#'   n_sims = 3,
#'   n = 30,
#'   family = ratiod_negbin_negbin(),
#'   priors = priors,
#'   seed = 42
#' )
#' print(sims)
#'
#' \donttest{
#' # Rank of each true coefficient among its posterior draws
#' ranks <- t(sapply(sims, function(sim) {
#'   fit <- tratio(y_num | y_denom ~ x1 + (1 | group),
#'                 data = as.data.frame(sim),
#'                 family = ratiod_negbin_negbin(), priors = priors,
#'                 control = list(iter = 400, chains = 1, seed = 1))
#'   beta <- c("beta_num[1]", "beta_num[2]", "beta_denom[1]", "beta_denom[2]")
#'   draws <- as.matrix(draws_wide(fit, "beta_num", "beta_denom")[, beta])
#'   colSums(sweep(draws, 2, coef(sim), "<"))
#' }))
#' ranks
#' }
#'
#' @seealso [sim_ratiod()] for single dataset simulation
#'
#' @export
sim_ratiod_sbc <- function(n_sims = 100,
                           n = 100,
                           family = ratiod_negbin_negbin(),
                           priors = NULL,
                           n_groups = 10,
                           seed = NULL) {

  n_sims <- check_count(n_sims, "`n_sims`")
  n <- check_count(n, "`n`")
  n_groups <- check_count(n_groups, "`n_groups`")

  if (!is.null(seed)) set.seed(seed)

  model_type <- get_hmc_model_type(family)
  priors <- fill_priors(priors, model_type)

  distributions <- MODEL_TYPES[[model_type]]$distributions
  num_dist <- distributions[["num"]]
  denom_dist <- distributions[["denom"]]

  # The inflation designs have the same columns in every simulation, so their
  # sizes are read off one row per group
  inflation <- sim_inflation_design(family, x1 = rep(0, n_groups),
                                    x2 = rep(0L, n_groups),
                                    group = seq_len(n_groups), n_groups)

  sims <- vector("list", n_sims)

  for (i in seq_len(n_sims)) {
    # Draw parameters from the priors the fit uses
    beta_num <- pp_draw_prior(priors$beta, 2)
    beta_denom <- if (denom_dist != "fixed") pp_draw_prior(priors$beta, 2)
    sigma_re <- pp_draw_prior(priors$sigma, 1)

    phi_num <- if (pp_has_dispersion(num_dist)) pp_draw_prior(priors$phi, 1) else NA_real_
    phi_denom <- if (pp_has_dispersion(denom_dist)) pp_draw_prior(priors$phi, 1) else NA_real_
    beta_zi <- if (!is.null(inflation$X_zi)) pp_draw_inflation(inflation$X_zi, priors$zi, 1L)[1, ]
    beta_oi <- if (!is.null(inflation$X_oi)) pp_draw_inflation(inflation$X_oi, priors$zi, 1L)[1, ]

    # Simulate data with these parameters
    sims[[i]] <- sim_ratiod(
      n = n,
      family = family,
      beta_num = beta_num,
      beta_denom = beta_denom,
      sigma_re = sigma_re,
      phi_num = phi_num,
      phi_denom = phi_denom,
      n_groups = n_groups,
      beta_zi = beta_zi,
      beta_oi = beta_oi
    )
  }

  structure(
    sims,
    n_sims = n_sims,
    family = family,
    class = c("ratiod_sbc_sims", "list")
  )
}


#' @rdname sim_ratiod_sbc
#' @param x A ratiod_sbc_sims object
#' @param ... Ignored
#'
#' @export
print.ratiod_sbc_sims <- function(x, ...) {
  cat_title("tulpaRatio SBC simulations")

  cat("Simulations:", attr(x, "n_sims"), "\n")
  cat("Family:", attr(x, "family")$name, "\n")
  cat("Observations per sim:", x[[1]]$n, "\n")
  cat("Groups per sim:", x[[1]]$n_groups, "\n")


  invisible(x)
}
