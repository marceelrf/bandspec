# Band definitions --------------------------------------------------------------

.band_types <- c("gaussian", "lorentzian", "voigtian")
.shape_params <- list(
  gaussian   = c("x0", "sigma", "amp"),
  lorentzian = c("x0", "gamma", "amp"),
  voigtian   = c("x0", "sigma", "gamma", "amp")
)
.all_params <- c("x0", "sigma", "gamma", "amp")

#' Define a single band
#'
#' Constructors for one band of each line shape. Combine them with
#' [band_params()]. `amp` is the band **area** (see [profiles]).
#'
#' @param band_id Character. Unique band name (e.g. `"band_1"`, `"amide_I"`).
#' @param x0 Initial centre position.
#' @param sigma Initial Gaussian standard deviation (> 0).
#' @param gamma Initial Lorentzian half width at half maximum (> 0).
#' @param amp Initial band area (>= 0).
#' @param lower,upper Optional named numeric vectors with bounds for the fit,
#'   e.g. `lower = c(x0 = 1060, sigma = 2)`, `upper = c(x0 = 1080)`. Parameters
#'   not named get the defaults of [band_fit()].
#' @param fixed Optional character vector of parameters kept at their initial
#'   value during the fit, e.g. `fixed = "x0"`.
#'
#' @return A one-row [band_params()] tibble.
#' @seealso [band_params()], [band_fit()]
#' @examples
#' band_voigtian("band_1", x0 = 1070, sigma = 10, gamma = 2, amp = 25)
#' band_gaussian("OH", x0 = 3400, sigma = 100, amp = 1,
#'               lower = c(x0 = 3300), upper = c(x0 = 3500))
#' band_lorentzian("CH", x0 = 2900, gamma = 80, amp = 0.8, fixed = "x0")
#' @name band_shapes
NULL

#' @rdname band_shapes
#' @export
band_voigtian <- function(band_id, x0, sigma, gamma, amp,
                          lower = NULL, upper = NULL, fixed = NULL) {
  new_band("voigtian", band_id, x0, sigma, gamma, amp, lower, upper, fixed)
}

#' @rdname band_shapes
#' @export
band_gaussian <- function(band_id, x0, sigma, amp,
                          lower = NULL, upper = NULL, fixed = NULL) {
  new_band("gaussian", band_id, x0, sigma, NA_real_, amp, lower, upper, fixed)
}

#' @rdname band_shapes
#' @export
band_lorentzian <- function(band_id, x0, gamma, amp,
                            lower = NULL, upper = NULL, fixed = NULL) {
  new_band("lorentzian", band_id, x0, NA_real_, gamma, amp, lower, upper, fixed)
}

new_band <- function(type, band_id, x0, sigma, gamma, amp, lower, upper, fixed,
                     call = rlang::caller_env()) {
  if (!is.character(band_id) || length(band_id) != 1L || is.na(band_id) || !nzchar(band_id)) {
    rlang::abort("`band_id` must be a single non-empty string.", call = call)
  }
  vals <- list(x0 = x0, sigma = sigma, gamma = gamma, amp = amp)
  for (p in .shape_params[[type]]) {
    v <- vals[[p]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) {
      rlang::abort(sprintf("`%s` of band '%s' must be a single finite number.", p, band_id),
                   call = call)
    }
  }
  if (type != "lorentzian" && sigma <= 0) {
    rlang::abort(sprintf("`sigma` of band '%s' must be > 0.", band_id), call = call)
  }
  if (type != "gaussian" && gamma <= 0) {
    rlang::abort(sprintf("`gamma` of band '%s' must be > 0.", band_id), call = call)
  }
  lower <- check_bounds(lower, type, band_id, "lower", call)
  upper <- check_bounds(upper, type, band_id, "upper", call)
  if (is.null(fixed)) fixed <- character()
  bad <- setdiff(fixed, .shape_params[[type]])
  if (length(bad)) {
    rlang::abort(sprintf("Band '%s' (%s) cannot fix unknown parameter(s): %s.",
                         band_id, type, paste(bad, collapse = ", ")), call = call)
  }
  new_band_params(tibble::tibble(
    band_id = band_id, type = type,
    x0 = as.numeric(x0), sigma = as.numeric(sigma),
    gamma = as.numeric(gamma), amp = as.numeric(amp),
    lower = list(lower), upper = list(upper), fixed = list(as.character(fixed))
  ))
}

check_bounds <- function(b, type, band_id, what, call) {
  if (is.null(b)) return(stats::setNames(numeric(), character()))
  if (is.list(b)) b <- unlist(b)
  if (!is.numeric(b) || is.null(names(b)) || any(!nzchar(names(b)))) {
    rlang::abort(sprintf("`%s` of band '%s' must be a named numeric vector, e.g. c(x0 = 1000).",
                         what, band_id), call = call)
  }
  bad <- setdiff(names(b), .shape_params[[type]])
  if (length(bad)) {
    rlang::abort(sprintf("`%s` of band '%s' (%s) has unknown parameter(s): %s.",
                         what, band_id, type, paste(bad, collapse = ", ")), call = call)
  }
  b
}

#' Combine bands into a parameter table
#'
#' Collects bands defined with [band_voigtian()], [band_gaussian()] and
#' [band_lorentzian()] into one tibble of class `band_params`, with one row
#' per band and the columns `band_id`, `type`, `x0`, `sigma`, `gamma`, `amp`,
#' plus the list-columns `lower`, `upper` and `fixed` holding the fit
#' constraints.
#'
#' A plain data frame with at least `band_id`, `type`, `x0`, `amp` and the
#' width columns needed by each type (`sigma` and/or `gamma`) is also accepted
#' wherever a `band_params` object is expected; use [as_band_params()] to
#' convert it, for example after editing initial values in a spreadsheet or
#' getting them from [band_app()].
#'
#' @param ... Bands, or `band_params` objects, to combine.
#' @return A `band_params` tibble.
#' @examples
#' params <- band_params(
#'   band_voigtian("band_1", x0 = 1070, sigma = 10, gamma = 2, amp = 25),
#'   band_voigtian("band_2", x0 = 1128, sigma = 4, gamma = 15, amp = 30),
#'   band_gaussian("band_3", x0 = 1168, sigma = 5, amp = 2)
#' )
#' params
#' @export
band_params <- function(...) {
  bands <- rlang::list2(...)
  if (length(bands) == 1L && is.list(bands[[1]]) && !is.data.frame(bands[[1]])) {
    bands <- bands[[1]]
  }
  if (!length(bands)) rlang::abort("At least one band is needed.")
  bands <- lapply(bands, as_band_params)
  out <- dplyr::bind_rows(lapply(bands, tibble::as_tibble))
  validate_band_params(out)
  new_band_params(out)
}

#' Convert a data frame to `band_params`
#'
#' @param x A data frame with the columns `band_id`, `type`, `x0`, `amp` and
#'   `sigma` and/or `gamma`. Missing `lower`, `upper` and `fixed` columns are
#'   created empty. A [band_fit()] object gives its fitted parameters, ready
#'   to be used as starting values for another fit.
#' @param ... Not used.
#' @return A `band_params` tibble.
#' @examples
#' df <- data.frame(band_id = c("OH", "CH"), type = c("gaussian", "lorentzian"),
#'                  x0 = c(3400, 2900), amp = c(1, 0.8),
#'                  sigma = c(100, NA), gamma = c(NA, 80))
#' as_band_params(df)
#' @export
as_band_params <- function(x, ...) UseMethod("as_band_params")

#' @export
as_band_params.band_params <- function(x, ...) x

#' @export
as_band_params.data.frame <- function(x, ...) {
  x <- tibble::as_tibble(x)
  if (!"sigma" %in% names(x)) x$sigma <- NA_real_
  if (!"gamma" %in% names(x)) x$gamma <- NA_real_
  n <- nrow(x)
  if (!"lower" %in% names(x)) x$lower <- rep(list(stats::setNames(numeric(), character())), n)
  if (!"upper" %in% names(x)) x$upper <- rep(list(stats::setNames(numeric(), character())), n)
  if (!"fixed" %in% names(x)) x$fixed <- rep(list(character()), n)
  if ("band_id" %in% names(x)) x$band_id <- as.character(x$band_id)
  if ("type" %in% names(x)) x$type <- normalise_type(x$type)
  validate_band_params(x)
  x <- x[c("band_id", "type", .all_params, "lower", "upper", "fixed",
           setdiff(names(x), c("band_id", "type", .all_params, "lower", "upper", "fixed")))]
  new_band_params(x)
}

#' @export
as_band_params.default <- function(x, ...) {
  rlang::abort(sprintf("Cannot convert an object of class '%s' to band_params.",
                       class(x)[1]))
}

normalise_type <- function(type) {
  type <- tolower(as.character(type))
  type[type %in% c("gauss", "gaussian")] <- "gaussian"
  type[type %in% c("lorentz", "lorentzian", "cauchy")] <- "lorentzian"
  type[type %in% c("voigt", "voigtian")] <- "voigtian"
  type
}

validate_band_params <- function(x, call = rlang::caller_env()) {
  need <- c("band_id", "type", "x0", "amp")
  miss <- setdiff(need, names(x))
  if (length(miss)) {
    rlang::abort(sprintf("Band parameters are missing column(s): %s.",
                         paste(miss, collapse = ", ")), call = call)
  }
  if (anyDuplicated(x$band_id)) {
    rlang::abort(sprintf("Duplicated band_id: %s.",
                         paste(unique(x$band_id[duplicated(x$band_id)]), collapse = ", ")),
                 call = call)
  }
  bad <- setdiff(unique(x$type), .band_types)
  if (length(bad)) {
    rlang::abort(sprintf("Unknown band type(s): %s. Use gaussian, lorentzian or voigtian.",
                         paste(bad, collapse = ", ")), call = call)
  }
  for (i in seq_len(nrow(x))) {
    for (p in .shape_params[[x$type[i]]]) {
      v <- x[[p]][i]
      if (!is.finite(v)) {
        rlang::abort(sprintf("Band '%s' (%s) needs a finite `%s`.", x$band_id[i], x$type[i], p),
                     call = call)
      }
    }
  }
  invisible(x)
}

new_band_params <- function(x) {
  tibble::new_tibble(x, class = "band_params")
}

#' @export
print.band_params <- function(x, ...) {
  cat(sprintf("<band_params> %d band%s\n", nrow(x), if (nrow(x) == 1) "" else "s"))
  core <- tibble::as_tibble(x)[c("band_id", "type", .all_params)]
  print(core, ...)
  cons <- describe_constraints(x)
  if (length(cons)) {
    cat("Constraints:\n")
    cat(paste0("  ", cons), sep = "\n")
  }
  invisible(x)
}

describe_constraints <- function(x) {
  out <- character()
  for (i in seq_len(nrow(x))) {
    parts <- character()
    lo <- if ("lower" %in% names(x)) x$lower[[i]] else NULL
    up <- if ("upper" %in% names(x)) x$upper[[i]] else NULL
    for (p in union(names(lo), names(up))) {
      l <- if (p %in% names(lo)) format(lo[[p]]) else "."
      u <- if (p %in% names(up)) format(up[[p]]) else "."
      parts <- c(parts, sprintf("%s in [%s, %s]", p, l, u))
    }
    fx <- if ("fixed" %in% names(x)) x$fixed[[i]] else character()
    if (length(fx)) parts <- c(parts, paste(paste(fx, collapse = ", "), "fixed"))
    if (length(parts)) out <- c(out, sprintf("%s: %s", x$band_id[i], paste(parts, collapse = "; ")))
  }
  out
}

# Keep the class through dplyr verbs only when the result is still valid.
#' @export
`[.band_params` <- function(x, ...) {
  out <- NextMethod()
  if (is.data.frame(out) && all(c("band_id", "type", "x0", "amp") %in% names(out))) {
    out
  } else {
    tibble::as_tibble(out)
  }
}
