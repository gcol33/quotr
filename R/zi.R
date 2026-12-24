#' Inflation specification implied by a model family
#' @keywords internal
family_inflation_spec <- function(family) {
  if (!isTRUE(family$zero_inflated) && !isTRUE(family$one_inflated)) return(NULL)
  type <- switch(family$numerator$distribution,
    zero_inflated_poisson = "zi_poisson",
    zero_inflated_neg_binomial = "zi_negbin",
    zero_inflated_binomial = "zi_binomial",
    hurdle_poisson = "hurdle_poisson",
    hurdle_neg_binomial = "hurdle_negbin",
    hurdle_binomial = "hurdle_binomial",
    one_inflated_binomial = "oi_binomial",
    zero_one_inflated_binomial = "zoib"
  )
  if (is.null(type)) {
    stop("Unknown inflated numerator: ", family$numerator$distribution, call. = FALSE)
  }
  structure(list(type = type,
                 formula = if (type == "oi_binomial") family$oi_formula else family$zi_formula,
                 oi_formula = family$oi_formula,
                 distribution = switch(family$numerator$base_distribution,
                                       neg_binomial_2 = "negbin",
                                       family$numerator$base_distribution)),
            class = "ratiod_zi")
}


#' Inflation component of a family on a data frame
#'
#' @param family A `ratiod_family` object.
#' @param data Data frame holding the variables of the family's `zi_formula`
#'   and `oi_formula`.
#' @return `NULL` for a family without inflation. Otherwise a list with the
#'   inflation `type`, the designs `X_zi` and `X_oi` of the zero (or hurdle)
#'   and one-inflation probabilities, `NULL` where the type has none, and
#'   their links `link_zi` and `link_oi`.
#' @keywords internal
inflation_design <- function(family, data) {
  zi <- validate_zi(family_inflation_spec(family), data)
  if (is.null(zi)) return(NULL)
  info <- prepare_zi_for_hmc(zi, data, nrow(data))
  links <- family_links(family, get_hmc_model_type(family))
  list(type = info$type,
       X_zi = if (info$p_zi > 0L) info$X_zi,
       X_oi = if (info$p_oi > 0L) info$X_oi,
       link_zi = links$zi,
       link_oi = links$oi)
}


#' Inflation probabilities at given coefficients
#'
#' @param design An `inflation_design()`.
#' @param beta_zi,beta_oi Coefficients of the two designs, on the link scale.
#' @return List with the probabilities `zi` and `oi` at each row, `NULL`
#'   where the type has none: the structural-zero probability of a
#'   zero-inflated family, the probability of a positive count of a hurdle
#'   family, the structural-one probability.
#' @keywords internal
inflation_probabilities <- function(design, beta_zi, beta_oi) {
  prob <- function(X, beta, link) {
    if (!is.null(X)) pp_linkinv(link)(as.numeric(X %*% beta))
  }
  list(zi = prob(design$X_zi, beta_zi, design$link_zi),
       oi = prob(design$X_oi, beta_oi, design$link_oi))
}


#' Print an inflation specification
#' @keywords internal
#' @noRd
#' @param x A ratiod_zi object
#' @param ... Additional arguments (ignored)
#'
#' @return Invisibly returns the input
#' @export
print.ratiod_zi <- function(x, ...) {
  type_label <- switch(x$type,
    "zi_poisson" = "Zero-Inflated Poisson",
    "zi_negbin" = "Zero-Inflated Negative Binomial",
    "hurdle_poisson" = "Hurdle Poisson",
    "hurdle_negbin" = "Hurdle Negative Binomial",
    "zi_binomial" = "Zero-Inflated Binomial",
    "hurdle_binomial" = "Hurdle Binomial",
    "oi_binomial" = "One-Inflated Binomial",
    "zoib" = "Zero-and-One-Inflated Binomial",
    x$type
  )

  cat_title("tulpaRatio Zero-Inflation Specification", blank = FALSE)
  cat("Type:", type_label, "\n")

  if (identical(x$type, "zoib")) {
    if (is.null(x$formula)) {
      cat("Zero-inflation formula: ~ 1 (intercept only)\n")
    } else {
      cat("Zero-inflation formula:", deparse(x$formula), "\n")
    }
    if (is.null(x$oi_formula)) {
      cat("One-inflation formula: ~ 1 (intercept only)\n")
    } else {
      cat("One-inflation formula:", deparse(x$oi_formula), "\n")
    }
  } else if (is.null(x$formula)) {
    cat("Formula: ~ 1 (intercept only)\n")
  } else {
    cat("Formula:", deparse(x$formula), "\n")
  }

  invisible(x)
}


#' Validate ZI specification
#'
#' @param zi A ratiod_zi object or NULL
#' @param data Data frame for checking formula variables
#'
#' @return Validated ratiod_zi object or NULL
#' @keywords internal
validate_zi <- function(zi, data = NULL) {
  if (is.null(zi)) {
    return(NULL)
  }

  if (!inherits(zi, "ratiod_zi")) {
    stop("`zi` must be a ratiod_zi object derived from an inflated family", call. = FALSE)
  }

  valid_types <- setdiff(cpp_enum_names("zi"), "none")
  if (!zi$type %in% valid_types) {
    stop("Unknown ZI type: ", zi$type, call. = FALSE)
  }

  # Validate formula variables exist in data and are complete: the design
  # keeps every row, and a missing value has no place in it
  check_vars <- function(formula, label) {
    formula_vars <- all.vars(formula)
    missing_vars <- setdiff(formula_vars, names(data))
    if (length(missing_vars) > 0) {
      stop(label, " formula contains variables not in data: ",
           paste(missing_vars, collapse = ", "), call. = FALSE)
    }
    incomplete <- formula_vars[vapply(formula_vars, function(v) anyNA(data[[v]]),
                                      logical(1))]
    if (length(incomplete) > 0) {
      stop(label, " formula variables have missing values: ",
           paste(incomplete, collapse = ", "),
           ". Remove or impute those rows before fitting.", call. = FALSE)
    }
  }
  if (!is.null(zi$formula) && !is.null(data)) check_vars(zi$formula, "ZI")

  if (identical(zi$type, "zoib") && !is.null(zi$oi_formula) && !is.null(data)) {
    check_vars(zi$oi_formula, "ZOIB one-inflation")
  }

  zi
}


#' Build a design matrix for a ZI/OI component from an optional formula
#' @keywords internal
build_zi_design_matrix <- function(formula, data, N, suffix) {
  if (is.null(formula) || identical(formula, ~1)) {
    X <- matrix(1, nrow = N, ncol = 1)
    colnames(X) <- paste0("(Intercept)", suffix)
  } else {
    # Every row is kept, so the design stays aligned with the rows of `data`
    X <- model.matrix(formula, data = model.frame(formula, data = data,
                                                  na.action = na.pass))
  }
  X
}
