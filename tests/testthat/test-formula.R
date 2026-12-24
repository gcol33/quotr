test_that("combined formula syntax works: num | denom ~ x", {
  df <- data.frame(
    y_num = rpois(100, 10),
    y_denom = rpois(100, 20),
    x = rnorm(100),
    site = rep(1:10, each = 10)
  )

  f <- ratiod_formula(
    formula = y_num | y_denom ~ x + (1 | site),
    data = df
  )

  expect_s3_class(f, "ratiod_formula")
  expect_equal(f$numerator$response_var, "y_num")
  expect_equal(f$denominator$response_var, "y_denom")
  expect_equal(ncol(f$numerator$X), 2)  # intercept + x
  expect_equal(ncol(f$denominator$X), 2)  # same predictors
  expect_length(f$numerator$random_effects, 1)
  expect_length(f$denominator$random_effects, 1)
})

test_that("combined formula with additional process-specific terms", {
  df <- data.frame(
    y_num = rpois(100, 10),
    y_denom = rpois(100, 20),
    x = rnorm(100),
    z = rnorm(100),
    site = rep(1:10, each = 10)
  )

  f <- ratiod_formula(
    formula = y_num | y_denom ~ (1 | site),
    formula_num = ~ x,
    formula_denom = ~ z,
    data = df
  )

  # Numerator: intercept + x
  expect_equal(ncol(f$numerator$X), 2)
  expect_true("x" %in% colnames(f$numerator$X))

  # Denominator: intercept + z
  expect_equal(ncol(f$denominator$X), 2)
  expect_true("z" %in% colnames(f$denominator$X))
})

test_that("separate formula syntax works", {
  df <- data.frame(
    y_num = rpois(100, 10),
    y_denom = rpois(100, 20),
    x = rnorm(100),
    site = rep(1:10, each = 10)
  )

  f <- ratiod_formula(
    formula = y_num ~ x + (1 | site),
    formula_denom = y_denom ~ (1 | site),
    data = df
  )

  expect_equal(f$numerator$response_var, "y_num")
  expect_equal(f$denominator$response_var, "y_denom")
  expect_equal(ncol(f$numerator$X), 2)  # intercept + x
  expect_equal(ncol(f$denominator$X), 1)  # intercept only
})

test_that("separate formula requires formula_denom", {
  df <- data.frame(
    y_num = rpois(100, 10),
    x = rnorm(100)
  )

  expect_error(
    ratiod_formula(
      formula = y_num ~ x,
      data = df
    ),
    "formula_denom.*required"
  )
})

test_that("offset() is rejected", {
  df <- data.frame(
    y_num = rpois(100, 10),
    y_denom = rpois(100, 20),
    x = rnorm(100),
    effort = runif(100, 1, 10)
  )

  expect_error(
    ratiod_formula(
      formula = y_num | y_denom ~ x + offset(log(effort)),
      data = df
    ),
    "offset\\(\\) is not allowed"
  )
})

test_that("shared = ~ 0 triggers warning", {
  df <- data.frame(
    y_num = rpois(100, 10),
    y_denom = rpois(100, 20),
    x = rnorm(100),
    site = rep(1:10, each = 10)
  )

  expect_warning(
    ratiod_formula(
      formula = y_num | y_denom ~ x + (1 | site),
      shared = ~ 0,
      data = df
    ),
    "independence"
  )
})

test_that("random effects are correctly inferred as shared", {
  df <- data.frame(
    y_num = rpois(100, 10),
    y_denom = rpois(100, 20),
    x = rnorm(100),
    site = rep(1:10, each = 10)
  )

  f <- ratiod_formula(
    formula = y_num | y_denom ~ x + (1 | site),
    data = df
  )

  # Site should be inferred as shared (appears in both)
  expect_equal(f$shared$type, "inferred")
  expect_length(f$shared$random_effects, 1)
})

test_that("different RE in each process are handled", {
  df <- data.frame(
    y_num = rpois(100, 10),
    y_denom = rpois(100, 20),
    x = rnorm(100),
    site = rep(1:10, each = 10),
    observer = rep(1:5, 20)
  )

  f <- ratiod_formula(
    formula = y_num ~ x + (1 | site) + (1 | observer),
    formula_denom = y_denom ~ (1 | site),
    data = df
  )

  # Numerator has 2 RE, denominator has 1
  expect_length(f$numerator$random_effects, 2)
  expect_length(f$denominator$random_effects, 1)

  # Only site is shared
  expect_equal(f$shared$type, "inferred")
  expect_length(f$shared$random_effects, 1)
  expect_equal(f$shared$random_effects[[1]]$group_var, "site")
})

test_that("model matrix is built correctly with factors", {
  df <- data.frame(
    y = rpois(100, 10),
    n = rpois(100, 20),
    x1 = rnorm(100),
    x2 = rnorm(100),
    cat = factor(rep(c("A", "B"), 50))
  )

  f <- ratiod_formula(
    formula = y | n ~ x1 + x2 + cat,
    data = df
  )

  # Intercept + x1 + x2 + catB
  expect_equal(ncol(f$numerator$X), 4)
  expect_true("(Intercept)" %in% colnames(f$numerator$X))
  expect_true("catB" %in% colnames(f$numerator$X))
})

test_that("missing variables trigger errors", {
  df <- data.frame(
    y_num = rpois(100, 10),
    x = rnorm(100)
  )

  expect_error(
    ratiod_formula(
      formula = y_num | missing_var ~ x,
      data = df
    ),
    "not found in data"
  )
})

test_that("(1 | a:b) groups by the interaction, as the second term of (1 | a/b)", {
  df <- data.frame(site = factor(rep(1:3, each = 4)), plot = factor(rep(1:2, 6)))
  inter <- tulpaRatio:::extract_random_effects(quote((1 | site:plot)), df)
  nested <- tulpaRatio:::extract_random_effects(quote((1 | site/plot)), df)
  expect_length(inter, 1L)
  expect_identical(inter[[1]]$group_var, "site:plot")
  expect_identical(inter[[1]]$group, nested[[2]]$group)
  expect_identical(inter[[1]]$n_groups, 6L)
  expect_error(tulpaRatio:::extract_random_effects(quote((1 | site:block)), df),
               "'block' not found")
})

test_that("random-effect terms are removed without touching inline transforms", {
  rre <- function(f) deparse(tulpaRatio:::remove_random_effects(f))
  expect_identical(rre(y ~ x + I(x^2) + (1 | site)), "y ~ x + I(x^2)")
  expect_identical(rre(y ~ log(x) + (1 + x || site) + poly(z, 2)), "y ~ log(x) + poly(z, 2)")
  expect_identical(rre(y ~ (1 | site)), "y ~ 1")
  expect_identical(rre(y ~ 0 + x + (1 | a/b)), "y ~ 0 + x")
})

test_that("a formula with transforms and a random effect fits", {
  skip_on_cran()
  set.seed(2)
  df <- data.frame(count = rpois(60, 20), effort = rgamma(60, 10, 1),
                   x = runif(60, 1, 3), site = factor(rep(1:6, 10)))
  fit <- tratio(count | effort ~ log(x) + I(x^2) + (1 | site), data = df,
                family = ratiod_poisson_gamma(),
                control = list(iter = 200, chains = 1, seed = 1))
  expect_named(coef(fit), c("num:(Intercept)", "num:log(x)", "num:I(x^2)",
                            "denom:(Intercept)", "denom:log(x)", "denom:I(x^2)"))
})

test_that("ratiod_formula parses basic formula", {
  df <- data.frame(
    count = rpois(10, 10),
    total = rpois(10, 100) + 10,
    x = rnorm(10)
  )

  formula <- ratiod_formula(count | total ~ x, data = df)
  expect_s3_class(formula, "ratiod_formula")
  expect_true("numerator" %in% names(formula))
  expect_true("denominator" %in% names(formula))
})

test_that("ratiod_formula rejects offset", {
  df <- data.frame(
    count = rpois(10, 10),
    total = rpois(10, 100) + 10,
    x = rnorm(10),
    effort = runif(10, 1, 5)
  )

  expect_error(
    ratiod_formula(count | total ~ x + offset(log(effort)), data = df),
    "offset"
  )
})

test_that("ratiod_formula parses random effects", {
  df <- data.frame(
    count = rpois(20, 10),
    total = rpois(20, 100) + 10,
    x = rnorm(20),
    site = factor(rep(1:5, each = 4))
  )

  formula <- ratiod_formula(count | total ~ x + (1 | site), data = df)
  expect_true(length(formula$numerator$random_effects) > 0)
})

test_that("a random-effect term drops its intercept the three ways a formula can", {
  set.seed(1)
  df <- data.frame(
    count = rpois(20, 10),
    total = rpois(20, 100) + 10,
    x = rnorm(20),
    site = factor(rep(1:5, each = 4))
  )
  term <- function(f) ratiod_formula(f, data = df)$numerator$random_effects[[1]]

  for (f in list(count | total ~ x + (0 + x | site),
                 count | total ~ x + (-1 + x | site),
                 count | total ~ x + (x - 1 | site))) {
    re <- term(f)
    expect_false(re$has_intercept)
    expect_identical(re$slope_vars, "x")
    expect_equal(unname(re$slope_matrix[, 1]), df$x)
  }
  for (f in list(count | total ~ x + (x | site),
                 count | total ~ x + (1 + x | site))) {
    re <- term(f)
    expect_true(re$has_intercept)
    expect_identical(re$slope_vars, "x")
  }
  re <- term(count | total ~ x + (1 | site))
  expect_true(re$has_intercept)
  expect_null(re$slope_vars)
})

test_that("a random-slope design keeps every row of the data", {
  df <- data.frame(
    count = rpois(20, 10),
    total = rpois(20, 100) + 10,
    x = c(NA, seq_len(19)),
    site = factor(rep(1:5, each = 4))
  )
  expanded <- random_slope_design(quote(x), df)
  expect_equal(nrow(expanded$slope_matrix), nrow(df))
  expect_equal(unname(expanded$slope_matrix[, "x"]), df$x)

  re <- ratiod_formula(count | total ~ 1 + (x | site),
                       data = df)$numerator$random_effects[[1]]
  expect_equal(nrow(re$slope_matrix), nrow(df))
  expect_equal(unname(re$slope_matrix[-1, 1]), df$x[-1])
})

parser_data <- function(n = 40, seed = 3) {
  set.seed(seed)
  data.frame(
    count = rpois(n, 5), total = rpois(n, 50) + 1L,
    x = rnorm(n), z = rnorm(n),
    a = factor(rep(1:4, each = n / 4)),
    b = factor(rep(1:2, n / 2)),
    c = factor(rep(1:5, n / 5)),
    site = factor(rep(seq_len(n / 5), each = 5))
  )
}

test_that("a backticked response, predictor or grouping name is read as the column it names", {
  df <- parser_data()
  names(df)[match(c("count", "total", "x", "site"), names(df))] <-
    c("my count", "my total", "my x", "my site")

  f <- ratiod_formula(`my count` | `my total` ~ `my x` + (1 + `my x` | `my site`),
                      data = df)
  expect_identical(f$numerator$response_var, "my count")
  expect_identical(f$denominator$response_var, "my total")
  expect_identical(f$numerator$response, df[["my count"]])
  expect_identical(colnames(f$numerator$X), c("(Intercept)", "`my x`"))
  re <- f$numerator$random_effects[[1]]
  expect_identical(re$group_var, "my site")
  expect_identical(re$group, as.integer(df[["my site"]]))
  expect_equal(unname(re$slope_matrix[, 1]), df[["my x"]])

  single <- ratiod_formula(`my count` ~ z, formula_denom = `my total` ~ 1,
                           data = df)
  expect_identical(single$numerator$response_var, "my count")
  expect_identical(single$denominator$response_var, "my total")
})

test_that("a response that is an expression is refused by name", {
  df <- parser_data()
  expect_error(ratiod_formula(log(count) | total ~ x, data = df),
               "numerator must be a column of `data`; 'log\\(count\\)'")
  expect_error(ratiod_formula(count | total + 1 ~ x, data = df),
               "denominator must be a column")
  expect_error(ratiod_formula(log(count) ~ x, formula_denom = total ~ 1, data = df),
               "response must be a column")
  expect_error(ratiod_formula(count | total | x ~ z, data = df),
               "exactly two responses")
})

test_that("grouping terms follow R's formula algebra", {
  df <- parser_data()
  groups <- function(g) {
    re <- tulpaRatio:::extract_random_effects(g, df)
    vapply(re, function(t) t$group_var, character(1))
  }
  for (g in list(quote((1 | a/b:c)), quote((1 | a/b)), quote((1 | a/b/c)),
                 quote((1 | a:b)), quote((1 | a)), quote((1 | a/(b:c))))) {
    expect_identical(groups(g),
                     attr(terms(tulpaRatio:::new_formula(NULL, g[[2]][[3]], baseenv())),
                          "term.labels"),
                     info = deparse(g))
  }
  expect_identical(groups(quote((1 | a/b:c))), c("a", "a:b:c"))

  nested <- tulpaRatio:::extract_random_effects(quote((1 | a/b:c)), df)
  expect_identical(nested[[2]]$nested_vars, c("a", "b", "c"))
  expect_identical(nested[[2]]$group,
                   as.integer(interaction(df[c("a", "b", "c")], drop = TRUE)))

  expect_error(groups(quote((1 | a + b))), "joined by ':' or '/'")
  expect_error(groups(quote((1 | 1))), "joined by ':' or '/'")
})

test_that("random-effect terms are read off the parse tree", {
  df <- parser_data()
  terms_of <- function(f) {
    re <- ratiod_formula(f, data = df)$numerator$random_effects
    vapply(re, function(t) t$original, character(1))
  }

  # A bar inside another call belongs to that call
  f <- ratiod_formula(count | total ~ I(x > 0 | z > 0) + (1 | site), data = df)
  expect_length(f$numerator$random_effects, 1L)
  expect_identical(colnames(f$numerator$X),
                   c("(Intercept)", "I(x > 0 | z > 0)TRUE"))

  # A slope whose expression holds a `+` is one term
  re <- ratiod_formula(count | total ~ x + (1 + I(x + z) | site),
                       data = df)$numerator$random_effects[[1]]
  expect_identical(re$slope_vars, "I(x + z)")
  expect_equal(unname(re$slope_matrix[, 1]), df$x + df$z)

  expect_identical(terms_of(count | total ~ x + ((1 | site)) - 1 + (0 + x || a)),
                   c("(1 | site)", "(0 + x || a)"))
  expect_identical(
    deparse(tulpaRatio:::remove_random_effects(y ~ x + (1 | site) - 1 + (0 + x || a))),
    "y ~ x - 1")
  expect_identical(
    deparse(tulpaRatio:::remove_random_effects(y ~ (1 | site) - 1)), "y ~ -1")

  expect_error(ratiod_formula(count | total ~ x + 1 | site, data = df),
               "goes in parentheses")
  expect_error(ratiod_formula(count | total ~ x - (1 | site), data = df),
               "cannot be subtracted")
  expect_error(ratiod_formula(count | total ~ x + (0 | site), data = df),
               "neither an intercept nor a slope")
})

test_that("offset() is found as a call, whatever the variables are named", {
  df <- parser_data()
  df$offset <- df$z
  df$my_offset <- df$z
  expect_s3_class(ratiod_formula(count | total ~ offset + my_offset, data = df),
                  "ratiod_formula")
  expect_error(ratiod_formula(count | total ~ x + stats::offset(z), data = df),
               "offset\\(\\) is not allowed")
  expect_error(ratiod_formula(count | total ~ x, formula_num = ~ offset(z), data = df),
               "offset\\(\\) is not allowed in the numerator formula")
})

test_that("a two-sided process formula adds its terms or is refused, never ignored", {
  df <- parser_data()

  one <- ratiod_formula(count | total ~ x, formula_num = ~ a,
                        formula_denom = ~ z, data = df)
  two <- ratiod_formula(count | total ~ x, formula_num = count ~ a,
                        formula_denom = total ~ z, data = df)
  expect_identical(colnames(two$numerator$X), c("(Intercept)", "x", "a2", "a3", "a4"))
  expect_identical(two$numerator$X, one$numerator$X)
  expect_identical(two$denominator$X, one$denominator$X)

  expect_error(
    ratiod_formula(count | total ~ x, formula_num = total ~ a, data = df),
    "`formula_num` names the response 'total', but the main formula gives 'count'")
  expect_error(
    ratiod_formula(count | total ~ x, formula_denom = z ~ a, data = df),
    "`formula_denom` names the response 'z', but the main formula gives 'total'")
  expect_error(
    ratiod_formula(count ~ x, formula_num = z ~ a, formula_denom = total ~ 1,
                   data = df),
    "`formula_num` names the response 'z'")
  expect_error(ratiod_formula(count | total ~ x, formula_num = "~ a", data = df),
               "`formula_num` must be a formula")
})

test_that("a formula's variables are looked up in its own environment after the data", {
  df <- parser_data()
  local({
    degree <- 2
    pp <- prior_predict(count | total ~ poly(x, degree) + (0 + poly(x, degree) | site),
                        family = ratiod_negbin_negbin(), data = df, n = 2)
    expect_equal(ncol(pp$beta_num), 3L)
  })
})

test_that("shared = ~ 0 and ~ -1 both mean independence; ~ (1 | g) is explicit", {
  df <- parser_data()
  for (s in list(~ 0, ~ -1, ~ 0 + 0)) {
    f <- suppressWarnings(ratiod_formula(count | total ~ x + (1 | site),
                                         shared = s, data = df))
    expect_identical(f$shared$type, "independent")
  }
  f <- ratiod_formula(count | total ~ x + (1 | site), shared = ~ (1 | a), data = df)
  expect_identical(f$shared$type, "explicit")
  expect_identical(f$shared$random_effects[[1]]$group_var, "a")
  expect_error(ratiod_formula(count | total ~ x, shared = y ~ (1 | a), data = df),
               "one-sided")
})

test_that("random slopes are rebuilt on new data with the training basis", {
  df <- parser_data(n = 60)
  rows <- c(3L, 17L, 18L, 41L, 60L)
  for (f in list(count | total ~ x + (1 + poly(x, 2) | site),
                 count | total ~ x + (1 + scale(x) | site),
                 count | total ~ x + (0 + x + I(x + z) | site),
                 count | total ~ x + (1 + x * z || site),
                 count | total ~ x + (0 + b | site),
                 count | total ~ x + (1 + c | site))) {
    object <- list(formula = ratiod_formula(f, data = df), data = df)
    term <- object$formula$numerator$random_effects[[1]]
    design <- tulpaRatio:::prediction_re_design(object, df[rows, ], TRUE, FALSE)
    expect_equal(design$slope_matrices[[1]],
                 term$slope_matrix[rows, , drop = FALSE],
                 ignore_attr = TRUE, info = deparse(f))
    expect_identical(colnames(design$slope_matrices[[1]]), term$slope_vars)
  }

  object <- list(formula = ratiod_formula(count | total ~ x + (1 + x | site),
                                          data = df), data = df)
  object$formula$numerator$random_effects[[1]]$slope_design <- NULL
  expect_error(tulpaRatio:::prediction_re_design(object, df[rows, ], TRUE, FALSE),
               "refit the model")
})

test_that("predict() on training rows equals fitted() under a poly() random slope", {
  skip_on_cran()
  set.seed(5)
  n <- 80
  df <- data.frame(x = runif(n, 1, 3), site = factor(rep(1:8, each = 10)))
  u <- rnorm(8, 0, 0.3)[df$site]
  df$trials <- 30L
  df$count <- rbinom(n, 30, plogis(-0.5 + 0.4 * df$x + u))
  names(df)[names(df) == "count"] <- "my count"

  fit <- tratio(`my count` | trials ~ x + (1 + poly(x, 2) || site), data = df,
                family = ratiod_binomial(),
                control = list(iter = 200, chains = 1, seed = 1))
  f <- fitted(fit, component = "ratio", summary = FALSE)$ratio
  rows <- c(2L, 11L, 35L, 36L, 80L)
  p <- predict(fit, newdata = df[rows, ], component = "ratio",
               summary = FALSE)$ratio
  expect_equal(unname(p), unname(f[, rows, drop = FALSE]))
})

test_that("a formula without an environment is read in the caller's", {
  df <- parser_data()
  f <- count | total ~ x + (1 | site)
  environment(f) <- NULL
  parsed <- ratiod_formula(f, data = df)
  expect_identical(colnames(parsed$numerator$X), c("(Intercept)", "x"))
})
