#' Parse and validate tulpaRatio formulas
#'
#' @description
#' Internal functions for parsing tulpaRatio formulas into a structured
#' specification for Stan model building.
#'
#' tulpaRatio supports a combined formula syntax:
#' - `num | denom ~ x + (1|group)` for shared predictors
#' - Separate `formula_num` and `formula_denom` for different predictors
#'
#' @name ratiod_formula
#' @keywords internal
NULL

#' Parse a tulpaRatio formula
#'
#' @description
#' Parses the main formula and optional process-specific formulas into
#' a structured specification. Supports both combined syntax
#' (`num | denom ~ x`) and separate formulas.
#'
#' @param formula Main formula. Can be:
#'   - Combined: `num | denom ~ predictors`
#'   - Numerator only: `num ~ predictors` (requires formula_denom)
#' @param formula_num Optional formula for numerator-specific predictors,
#'   added to those from the main formula. One-sided, `~ terms`; a two-sided
#'   formula is read the same way when its response is the numerator.
#' @param formula_denom Optional formula for denominator-specific predictors.
#'   With the combined syntax it is read as `formula_num` is. With a
#'   single-response main formula it is required and names the denominator:
#'   `denom ~ predictors`.
#' @param shared Formula for shared random effects. NULL = infer from formulas,
#'   `~ 0` = independence (triggers warning).
#' @param data Data frame containing all variables.
#'
#' @return A `ratiod_formula` object
#' @keywords internal
ratiod_formula <- function(formula,
                          formula_num = NULL,
                          formula_denom = NULL,
                          shared = NULL,
                          data) {

  parsed <- parse_main_formula(formula, data)
  env <- environment(formula) %||% parent.frame()

  if (parsed$type == "combined") {
    num_formula <- build_process_formula(parsed$num_var, parsed$rhs,
                                         formula_num, data, env, "formula_num")
    denom_formula <- build_process_formula(parsed$denom_var, parsed$rhs,
                                           formula_denom, data, env,
                                           "formula_denom")
  } else {
    if (is.null(formula_denom))

      stop(
        "When using single-response formula, `formula_denom` is required.\n",
        "Either use combined syntax: num | denom ~ x\n",
        "Or provide both formula and formula_denom.",
        call. = FALSE
      )

    num_formula <- build_process_formula(parsed$response, parsed$rhs,
                                         formula_num, data, env, "formula_num")
    denom_formula <- parse_denom_formula(formula_denom, data)
  }

  # Validate - no offsets allowed
  check_no_offset(num_formula$full_formula, "numerator")
  check_no_offset(denom_formula$full_formula, "denominator")

  # Handle shared structure
  shared_parsed <- parse_shared(shared, num_formula, denom_formula, data)

  structure(
    list(
      numerator = num_formula,
      denominator = denom_formula,
      shared = shared_parsed,
      original_formula = formula
    ),
    class = "ratiod_formula"
  )
}

#' Parse main formula to detect combined vs single syntax
#'
#' @param formula The formula to parse
#' @param data Data frame
#' @return List with type, response(s), and RHS
#' @keywords internal
parse_main_formula <- function(formula, data) {
  if (!inherits(formula, "formula")) {
    stop("`formula` must be a formula object", call. = FALSE)
  }

  if (length(formula) < 3) {
    stop("Formula must have response and predictors: response ~ predictors",
         call. = FALSE)
  }

  lhs <- formula[[2]]
  rhs <- formula[[3]]

  if (is_bar_call(lhs)) {
    # Combined syntax: num | denom
    if (!identical(lhs[[1]], as.name("|")) ||
        any(c("|", "||") %in% c(all.names(lhs[[2]]), all.names(lhs[[3]])))) {
      stop("Combined formula must have exactly two responses: num | denom ~ x",
           call. = FALSE)
    }

    num_var <- response_name(lhs[[2]], "numerator")
    denom_var <- response_name(lhs[[3]], "denominator")

    if (!num_var %in% names(data)) {
      stop(sprintf("Numerator variable '%s' not found in data", num_var),
           call. = FALSE)
    }
    if (!denom_var %in% names(data)) {
      stop(sprintf("Denominator variable '%s' not found in data", denom_var),
           call. = FALSE)
    }

    list(
      type = "combined",
      num_var = num_var,
      denom_var = denom_var,
      rhs = rhs
    )
  } else {
    response <- response_name(lhs, "response")
    if (!response %in% names(data)) {
      stop(sprintf("Response variable '%s' not found in data", response),
           call. = FALSE)
    }

    list(
      type = "single",
      response = response,
      rhs = rhs
    )
  }
}

#' Column name a response expression refers to
#'
#' A response is a column of the data, so its expression is one name; a
#' backticked name is read as the name it quotes.
#'
#' @param e Left-hand side expression of one process.
#' @param role Which response it is, for the error message.
#' @return The column name.
#' @keywords internal
response_name <- function(e, role) {
  if (!is.name(e)) {
    stop(sprintf(paste0("The %s must be a column of `data`; '%s' is an ",
                        "expression. Compute it as a column first."),
                 role, deparse1(e)), call. = FALSE)
  }
  as.character(e)
}

#' Formula from a left-hand side, a right-hand side and an environment
#'
#' @param lhs Language object, or `NULL` for a one-sided formula.
#' @param rhs Language object.
#' @param env Environment the formula's variables are looked up in after the
#'   data.
#' @return A formula.
#' @keywords internal
new_formula <- function(lhs, rhs, env) {
  f <- if (is.null(lhs)) call("~", rhs) else call("~", lhs, rhs)
  class(f) <- "formula"
  environment(f) <- env
  f
}

#' Build a process-specific formula
#'
#' @param response Response variable name
#' @param base_rhs RHS from main formula
#' @param additional Optional formula whose terms are added to `base_rhs`:
#'   one-sided, or two-sided with `response` on its left
#' @param data Data frame
#' @param env Environment of the main formula
#' @param arg Name of the argument `additional` came from, for error messages
#' @return Parsed formula specification
#' @keywords internal
build_process_formula <- function(response, base_rhs, additional, data, env,
                                  arg) {
  rhs <- base_rhs

  if (!is.null(additional)) {
    if (!inherits(additional, "formula")) {
      stop(sprintf("`%s` must be a formula", arg), call. = FALSE)
    }
    if (length(additional) == 3L) {
      named <- response_name(additional[[2]], paste0("response of `", arg, "`"))
      if (!identical(named, response)) {
        stop(sprintf(paste0("`%s` names the response '%s', but the main ",
                            "formula gives '%s' for that process. Write it ",
                            "one-sided: ~ %s"),
                     arg, named, response, deparse1(additional[[3]])),
             call. = FALSE)
      }
    }
    rhs <- call("+", rhs, additional[[length(additional)]])
  }

  parse_formula_components(new_formula(as.name(response), rhs, env), data)
}

#' Parse denominator-only formula
#'
#' @param formula Formula for denominator (response ~ predictors or ~ predictors)
#' @param data Data frame
#' @return Parsed formula specification
#' @keywords internal
parse_denom_formula <- function(formula, data) {
  if (!inherits(formula, "formula")) {
    stop("`formula_denom` must be a formula", call. = FALSE)
  }

  if (length(formula) == 3) {
    # Two-sided: response ~ predictors
    parse_formula_components(formula, data)
  } else {
    stop("`formula_denom` must include response: denom ~ predictors",
         call. = FALSE)
  }
}

#' Parse formula into fixed and random effect components
#'
#' @param f Formula with response
#' @param data Data frame
#' @return List with response, fixed effects matrix, random effects
#' @keywords internal
parse_formula_components <- function(f, data) {
  response_var <- response_name(f[[2]], "response")

  if (!response_var %in% names(data)) {
    stop(sprintf("Variable '%s' not found in data", response_var),
         call. = FALSE)
  }

  response <- data[[response_var]]

  random_effects <- extract_random_effects(f[[3]], data, environment(f))

  # Build fixed effects matrix
  fixed_formula <- remove_random_effects(f)
  mm <- build_model_matrix(fixed_formula, data)

  list(
    response_var = response_var,
    response = response,
    full_formula = f,
    fixed_formula = fixed_formula,
    X = mm$X,
    design = mm$design,
    random_effects = random_effects
  )
}

#' Check formula does not contain offset()
#'
#' @description
#' The tulpaRatio philosophy explicitly forbids offset terms. Offsets encode
#' the assumption that the ratio is the quantity of interest, which is
#' exactly the modelling approach this package rejects.
#'
#' @param f Formula to check
#' @param name Name for error messages
#' @keywords internal
check_no_offset <- function(f, name) {
  if (calls_function(f, "offset")) {
    stop(
      sprintf("offset() is not allowed in the %s formula.\n\n", name),
      "tulpaRatio does not model ratios directly. Instead, it jointly models the\n",
      "numerator and denominator processes with shared latent structure.\n",
      "Offsets encode the assumption that the ratio is the quantity of interest,\n",
      "which is exactly the modelling approach this package rejects.\n\n",
      "If you have exposure/effort data, include it as the denominator response.",
      call. = FALSE
    )
  }
}

#' Does an expression call a function
#'
#' Walks the parse tree, so a variable of the same name is not a call and
#' `pkg::fn()` is one.
#'
#' @param e A language object.
#' @param fn Function name.
#' @return Logical.
#' @keywords internal
calls_function <- function(e, fn) {
  if (!is.call(e)) return(FALSE)
  head <- e[[1]]
  if (is.call(head) && length(head) == 3L &&
      (identical(head[[1]], as.name("::")) || identical(head[[1]], as.name(":::")))) {
    head <- head[[3]]
  }
  if (identical(head, as.name(fn))) return(TRUE)
  for (i in seq_along(e)[-1L]) {
    if (is.call(e[[i]]) && calls_function(e[[i]], fn)) return(TRUE)
  }
  FALSE
}

#' Is an expression a `|` or `||` call
#'
#' @param e A language object.
#' @return Logical.
#' @keywords internal
is_bar_call <- function(e) {
  is.call(e) && length(e) == 3L &&
    (identical(e[[1]], as.name("|")) || identical(e[[1]], as.name("||")))
}

#' Is an expression a sum the random-effect terms are looked for in
#'
#' A `+`, a `-` or a parenthesis: the calls that join the terms of a
#' right-hand side. Every other call (`I()`, `poly()`, `:`, `*`, ...) is one
#' term and is left whole.
#'
#' @param e A language object.
#' @return Logical.
#' @keywords internal
is_term_sum <- function(e) {
  is.call(e) && (identical(e[[1]], as.name("+")) ||
                 identical(e[[1]], as.name("-")) ||
                 identical(e[[1]], as.name("(")))
}

#' The `lhs | group` call of a random-effect term
#'
#' @param e A language object.
#' @return The `|` or `||` call inside the parentheses of `(lhs | group)`, or
#'   `NULL` when `e` is not a random-effect term.
#' @keywords internal
random_effect_bar <- function(e) {
  if (!(is.call(e) && identical(e[[1]], as.name("(")))) return(NULL)
  inner <- e[[2]]
  while (is.call(inner) && identical(inner[[1]], as.name("("))) inner <- inner[[2]]
  if (is_bar_call(inner)) inner else NULL
}

#' Is a formula term a random-effect term
#'
#' A parenthesised `|` or `||` call, as in `(1 | g)` or `(1 + x || g)`.
#'
#' @param e A language object.
#' @return Logical.
#' @keywords internal
is_random_effect_term <- function(e) {
  !is.null(random_effect_bar(e))
}

#' Random-effect terms of a right-hand side
#'
#' Walks the sum the right-hand side is and collects the `lhs | group` call of
#' every parenthesised bar term in it. A bar inside another call, as in
#' `I(a | b)`, belongs to that call.
#'
#' @param e Right-hand side of a formula, a language object.
#' @return List of `|` and `||` calls, in formula order.
#' @keywords internal
random_effect_terms <- function(e) {
  bar <- random_effect_bar(e)
  if (!is.null(bar)) return(list(bar))
  if (is_bar_call(e)) {
    stop(sprintf("A random-effect term goes in parentheses: (%s)", deparse1(e)),
         call. = FALSE)
  }
  if (!is_term_sum(e)) return(list())
  found <- lapply(seq_along(e)[-1L], function(i) random_effect_terms(e[[i]]))
  if (identical(e[[1]], as.name("-")) && length(found[[length(found)]]) > 0L) {
    stop(sprintf("A random-effect term cannot be subtracted: %s", deparse1(e)),
         call. = FALSE)
  }
  do.call(c, found)
}

#' Extract random effect specifications from a formula's right-hand side
#'
#' @description
#' Reads the random-effect terms off the parse tree, supporting:
#' - Random intercepts: `(1 | group)`
#' - Correlated random slopes: `(1 + x | group)` - estimates intercept-slope correlation
#' - Uncorrelated random slopes: `(1 + x || group)` - no correlation estimated
#' - Nested groups: `(1 | a/b)` expands to `(1|a) + (1|a:b)`
#' - Interactions: `(1 + x*z | group)` expands `x*z` to `x + z + x:z`
#' - Polynomials: `(1 + poly(x,2) | group)` creates columns for each poly term
#' - Inline transforms: `(1 + I(x^2) | group)` evaluates the transformation
#'
#' The `||` syntax is equivalent to `(1 | group) + (0 + x | group)` but more concise.
#'
#' @param rhs Right-hand side of a formula, a language object
#' @param data Data frame
#' @param env Environment the slope terms are evaluated in after `data`
#' @return List of random effect specifications, each containing:
#'   - `group_var`: Name of grouping variable
#'   - `group`: Integer vector of group indices (1-based)
#'   - `n_groups`: Number of unique groups
#'   - `has_intercept`: Whether term includes random intercept
#'   - `slope_vars`: Character vector of slope column names (NULL if none)
#'   - `slope_vars_clean`: Cleaned slope names for parameter output
#'   - `slope_matrix`: Matrix of slope values (n_obs x n_slopes) if slopes present
#'   - `slope_design`: What `slope_matrix_newdata()` rebuilds the slope
#'     columns from on new data
#'   - `correlated`: Whether slopes are correlated with intercept (TRUE for `|`, FALSE for `||`)
#'   - `original`: The term as written
#'   - `nested_vars`: The variables whose interaction is the grouping factor
#' @keywords internal
extract_random_effects <- function(rhs, data, env = parent.frame()) {
  random_effects <- list()

  for (bar in random_effect_terms(rhs)) {
    original <- deparse1(call("(", bar))
    slopes <- random_slope_design(bar[[2]], data, env)
    if (!slopes$has_intercept && is.null(slopes$slope_vars)) {
      stop(sprintf("Random-effect term '%s' has neither an intercept nor a slope",
                   original), call. = FALSE)
    }

    for (tv in grouping_terms(bar[[3]], data)) {
      group_factor <- if (length(tv) == 1L) {
        as.factor(data[[tv]])
      } else {
        interaction(data[tv], drop = TRUE)
      }

      random_effects[[length(random_effects) + 1L]] <- list(
        group_var = paste(tv, collapse = ":"),
        group = as.integer(group_factor),
        n_groups = nlevels(group_factor),
        has_intercept = slopes$has_intercept,
        slope_vars = slopes$slope_vars,
        slope_vars_clean = slopes$slope_vars_clean,
        slope_matrix = slopes$slope_matrix,
        slope_design = slopes$design,
        correlated = identical(bar[[1]], as.name("|")),
        original = original,
        nested_vars = tv
      )
    }
  }

  random_effects
}

#' Grouping factors of a random-effect term
#'
#' Expands the grouping expression by R's formula algebra: `a:b` groups by the
#' interaction of `a` and `b`, `a/b` is `a + a:b` and `a/b:c` is `a + a:b:c`.
#'
#' @param group Right-hand side of the bar, a language object.
#' @param data Data frame.
#' @return List of character vectors, one per grouping factor: the variables
#'   whose interaction it is.
#' @keywords internal
grouping_terms <- function(group, data) {
  if (!is_grouping_expression(group)) {
    stop(sprintf(paste0("Grouping term '%s' must be variable names joined ",
                        "by ':' or '/'"), deparse1(group)), call. = FALSE)
  }
  tt <- stats::terms(new_formula(NULL, group, baseenv()))
  vars <- vapply(as.list(attr(tt, "variables"))[-1L], as.character, character(1))
  for (v in vars) {
    if (!v %in% names(data)) {
      stop(sprintf("Grouping variable '%s' not found in data", v),
           call. = FALSE)
    }
  }
  factors <- attr(tt, "factors")
  lapply(seq_len(ncol(factors)), function(j) vars[factors[, j] > 0])
}

#' Is an expression variable names joined by `:` and `/`
#'
#' @param e A language object.
#' @return Logical.
#' @keywords internal
is_grouping_expression <- function(e) {
  if (is.name(e)) return(TRUE)
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1]], as.name("("))) return(is_grouping_expression(e[[2]]))
  length(e) == 3L &&
    (identical(e[[1]], as.name(":")) || identical(e[[1]], as.name("/"))) &&
    is_grouping_expression(e[[2]]) && is_grouping_expression(e[[3]])
}

#' Slope design of a random-effect term
#'
#' @description
#' Expands the left-hand side of a bar term with R's formula machinery:
#' - Interactions: `x*z` expands to `x + z + x:z`
#' - Polynomials: `poly(x, 2)` creates 2 columns
#' - Inline transforms: `I(x^2)` evaluates the transformation
#' - Factors: contrast columns next to a random intercept, one indicator
#'   column per level without one
#'
#' The intercept follows the lme4 convention, present unless removed:
#' `(x | g)` and `(1 + x | g)` have one, `(0 + x | g)`, `(-1 + x | g)` and
#' `(x - 1 | g)` have none. The slope columns are those of the model matrix of
#' the left-hand side without its intercept column, so `(f | g)` with a
#' three-level factor `f` has an intercept and two contrasts, and
#' `(0 + f | g)` has three indicators. Every row of `data` is kept, a missing
#' covariate included, so the slopes stay aligned with the rows.
#'
#' @param lhs Left-hand side of the bar, a language object
#' @param data Data frame containing the variables
#' @param env Environment the terms are evaluated in after `data`
#' @return List with:
#'   - `has_intercept`: Whether the term has a random intercept
#'   - `slope_vars`: Column names of the slope matrix (NULL if no slopes)
#'   - `slope_vars_clean`: Those names cleaned for parameter output
#'   - `slope_matrix`: Numeric matrix of slope values (n_obs x n_slopes)
#'   - `design`: The terms, factor levels and contrasts the matrix was built
#'     with, as `build_model_matrix()` records them, a data-dependent basis
#'     (`poly()`, `scale()`, `splines::ns()`) included
#' @keywords internal
random_slope_design <- function(lhs, data, env = parent.frame()) {
  tt <- stats::terms(new_formula(NULL, lhs, env))
  has_intercept <- attr(tt, "intercept") == 1L
  if (length(attr(tt, "term.labels")) == 0L) {
    return(list(has_intercept = has_intercept, slope_vars = NULL,
                slope_vars_clean = NULL, slope_matrix = NULL, design = NULL))
  }

  mm <- tryCatch(
    build_model_matrix(new_formula(NULL, lhs, env), data),
    error = function(e) {
      stop(sprintf("Failed to expand random slope terms '%s': %s",
                   deparse1(lhs), conditionMessage(e)), call. = FALSE)
    }
  )
  slope_matrix <- drop_intercept_column(mm$X)

  list(
    has_intercept = has_intercept,
    slope_vars = colnames(slope_matrix),
    slope_vars_clean = clean_slope_names(colnames(slope_matrix)),
    slope_matrix = slope_matrix,
    design = mm$design
  )
}

#' A model matrix without its intercept column
#'
#' @param X Model matrix.
#' @return `X` without the column named `(Intercept)`.
#' @keywords internal
drop_intercept_column <- function(X) {
  X[, colnames(X) != "(Intercept)", drop = FALSE]
}

#' Random-slope matrix for new data
#'
#' @param design The `design` list `random_slope_design()` recorded.
#' @param newdata Data frame holding the slope variables.
#' @return Slope matrix with the training column layout.
#' @keywords internal
slope_matrix_newdata <- function(design, newdata) {
  drop_intercept_column(design_matrix_newdata(design, newdata))
}

#' Clean up slope variable names for output
#'
#' @description
#' Converts model.matrix column names to cleaner versions for parameter naming.
#' E.g., "I(x^2)" becomes "x_sq", "x:z" becomes "x_z", etc.
#'
#' @param slope_vars Character vector of slope variable names
#' @return Character vector of cleaned names
#' @keywords internal
clean_slope_names <- function(slope_vars) {
  cleaned <- slope_vars

  # Handle I() wrapper - extract content
  cleaned <- gsub("^I\\((.+)\\)$", "\\1", cleaned)

  # Handle power notation: x^2 -> x_pow2

  cleaned <- gsub("\\^(\\d+)", "_pow\\1", cleaned)

  # Handle interactions: x:z -> x_z
  cleaned <- gsub(":", "_", cleaned)

  # Handle poly() columns: poly(x, 2)1 -> x_poly1
  # model.matrix names them like "poly(x, 2)1", "poly(x, 2)2"
  cleaned <- gsub("poly\\(([^,]+),\\s*\\d+\\)(\\d+)", "\\1_poly\\2", cleaned)

  # Handle ns() columns similarly
  cleaned <- gsub("ns\\(([^,]+),\\s*\\d+\\)(\\d+)", "\\1_ns\\2", cleaned)

  # Handle scale() - just extract variable name
  cleaned <- gsub("scale\\(([^)]+)\\)", "\\1_scaled", cleaned)

  # Handle log() - extract variable name
  cleaned <- gsub("log\\(([^)]+)\\)", "log_\\1", cleaned)

  # Handle sqrt()
  cleaned <- gsub("sqrt\\(([^)]+)\\)", "sqrt_\\1", cleaned)

  # Replace any remaining special characters with underscore

  cleaned <- gsub("[^a-zA-Z0-9_]", "_", cleaned)

  # Remove consecutive underscores
  cleaned <- gsub("_+", "_", cleaned)

  # Remove leading/trailing underscores
  cleaned <- gsub("^_|_$", "", cleaned)

  cleaned
}

#' Remove random effects from formula to get fixed effects only
#'
#' @param f Formula with potential random effects
#' @return Formula with only fixed effects
#' @keywords internal
remove_random_effects <- function(f) {
  fixed <- drop_random_effect_terms(f[[3]])
  f[[3]] <- if (is.null(fixed)) 1 else fixed
  f
}

#' A right-hand side without its random-effect terms
#'
#' Walks the same sum `random_effect_terms()` walks and rebuilds it from the
#' terms that are not bar terms.
#'
#' @param e A language object.
#' @return The expression without bar terms, or `NULL` when nothing is left.
#' @keywords internal
drop_random_effect_terms <- function(e) {
  if (is_random_effect_term(e)) return(NULL)
  if (!is_term_sum(e)) return(e)

  op <- e[[1]]
  kept <- lapply(seq_along(e)[-1L], function(i) drop_random_effect_terms(e[[i]]))
  if (length(kept) == 1L) {
    return(if (is.null(kept[[1]])) NULL else as.call(list(op, kept[[1]])))
  }
  left <- kept[[1]]
  right <- kept[[2]]
  if (is.null(right)) return(left)
  if (is.null(left)) {
    return(if (identical(op, as.name("-"))) call("-", right) else right)
  }
  as.call(list(op, left, right))
}

#' Build model matrix from fixed effects formula
#'
#' @param f Formula (response ~ fixed effects)
#' @param data Data frame
#' @return List with the model matrix `X` and its `design`: the terms without
#'   response, the factor levels and the contrasts it was built with, which
#'   `design_matrix_newdata()` reuses so new data get the same columns.
#' @keywords internal
build_model_matrix <- function(f, data) {
  mf <- model.frame(f, data = data, na.action = na.pass)
  tt <- terms(mf)
  X <- model.matrix(tt, data = mf)
  list(X = X,
       design = list(terms = stats::delete.response(tt),
                     xlevels = stats::.getXlevels(tt, mf),
                     contrasts = attr(X, "contrasts")))
}

#' Fixed-effects design matrix for new data
#'
#' Rebuilds the columns the fit was estimated with: factors take the training
#' levels and contrasts, so a level absent from `newdata` still has its column
#' and an unseen level is an error.
#'
#' @param design The `design` list `build_model_matrix()` recorded.
#' @param newdata Data frame holding the predictor variables.
#' @return Model matrix with the training column layout.
#' @keywords internal
design_matrix_newdata <- function(design, newdata) {
  mf <- model.frame(design$terms, newdata, xlev = design$xlevels,
                    na.action = na.pass)
  model.matrix(design$terms, mf, contrasts.arg = design$contrasts)
}

#' Parse shared formula specification
#'
#' @param shared Shared formula or NULL
#' @param num_parsed Parsed numerator formula
#' @param denom_parsed Parsed denominator formula
#' @param data Data frame
#' @return Shared structure specification
#' @keywords internal
parse_shared <- function(shared, num_parsed, denom_parsed, data) {
  if (is.null(shared)) {
    # Default: infer from matching random effects
    return(infer_shared_structure(num_parsed, denom_parsed))
  }

  if (!inherits(shared, "formula")) {
    stop("`shared` must be a formula or NULL", call. = FALSE)
  }
  if (length(shared) != 2L) {
    stop("shared formula should be one-sided: ~ (1 | group)", call. = FALSE)
  }

  # ~ 0 or ~ -1 means no shared structure
  tt <- stats::terms(shared)
  if (length(attr(tt, "term.labels")) == 0L && attr(tt, "intercept") == 0L) {
    warn_independence()
    return(list(
      type = "independent",
      random_effects = list(),
      warned = TRUE
    ))
  }

  list(
    type = "explicit",
    random_effects = extract_random_effects(shared[[2]], data,
                                            environment(shared)),
    warned = FALSE
  )
}


#' Infer shared structure from numerator and denominator formulas
#'
#' @param num_parsed Parsed numerator
#' @param denom_parsed Parsed denominator
#' @return Shared structure specification
#' @keywords internal
infer_shared_structure <- function(num_parsed, denom_parsed) {
  num_groups <- vapply(num_parsed$random_effects,
                       function(x) x$group_var, character(1))
  denom_groups <- vapply(denom_parsed$random_effects,
                         function(x) x$group_var, character(1))

  if (length(num_groups) == 0) num_groups <- character(0)
  if (length(denom_groups) == 0) denom_groups <- character(0)

  shared_groups <- intersect(num_groups, denom_groups)

  if (length(shared_groups) == 0) {
    return(list(
      type = "none",
      random_effects = list(),
      warned = FALSE
    ))
  }

  # Use RE specs from numerator for shared groups
  shared_re <- num_parsed$random_effects[num_groups %in% shared_groups]

  list(
    type = "inferred",
    random_effects = shared_re,
    warned = FALSE
  )
}

#' Warn about independence assumption
#' @keywords internal
warn_independence <- function() {
  warning(
    "You have specified `shared = ~ 0`, assuming independence between ",
    "numerator and denominator processes.\n\n",
    "This assumption is often violated in practice and can lead to spurious ",
    "ratio effects when both processes share unmeasured drivers.\n\n",
    "Consider whether shared random effects would be more appropriate.",
    call. = FALSE,
    immediate. = TRUE
  )
}

#' Print method for ratiod_formula
#'
#' @param x A ratiod_formula object
#' @param ... Ignored
#' @export
#' @keywords internal
print.ratiod_formula <- function(x, ...) {
  cat_title("tulpaRatio formula specification")

  cat("Numerator:", x$numerator$response_var, "\n")
  cat("  Fixed effects:", ncol(x$numerator$X), "coefficients\n")
  cat("  Random effects:", length(x$numerator$random_effects), "terms\n")

  cat("\nDenominator:", x$denominator$response_var, "\n")
  cat("  Fixed effects:", ncol(x$denominator$X), "coefficients\n")
  cat("  Random effects:", length(x$denominator$random_effects), "terms\n")

  cat("\nShared structure:", x$shared$type, "\n")
  if (length(x$shared$random_effects) > 0) {
    groups <- vapply(x$shared$random_effects,
                     function(r) r$group_var, character(1))
    cat("  Groups:", paste(groups, collapse = ", "), "\n")
  }

  invisible(x)
}
