#' Fit bands to a spectrum
#'
#' Fits the sum of the bands in `params` to one spectrum by non-linear least
#' squares with the Levenberg-Marquardt algorithm ([minpack.lm::nls.lm()]),
#' with bounds on every parameter. The model is built from `params`, so any
#' number and mix of Gaussian, Lorentzian and Voigt bands can be fitted
#' without writing the model function by hand.
#'
#' Pre-processing (smoothing, baseline correction, normalisation, cutting the
#' region) is done beforehand with tidyspec; `band_fit()` takes the result as
#' it is.
#'
#' @section Bounds:
#' Unless set per band with the `lower`/`upper` arguments of the band
#' constructors, the bounds are:
#' * `x0`: the start value +/- `x0_window`, or the spectral range when
#'   `x0_window = NULL`;
#' * `sigma`, `gamma`: from `width_min` (default: 1e-6 times the spectral
#'   range) to `width_max` (default: the spectral range);
#' * `amp`: from 0 to `Inf` (bands are positive).
#'
#' @section Fixed and shared parameters:
#' Parameters listed in the `fixed` argument of a band constructor keep their
#' start value. `share` ties parameters across bands so that they are fitted
#' as a single value: `share = "sigma"` gives all bands that have a `sigma`
#' the same value; `share = list(gamma = c("band_1", "band_2"))` ties only
#' those bands. Several parameters can be given, e.g.
#' `share = c("sigma", "gamma")`. A shared parameter starts at the mean of
#' the start values and its bounds are the intersection of the bands' bounds.
#'
#' @param .data A data frame in the tidyspec layout: one wavenumber column and
#'   one column per spectrum.
#' @param params A [band_params()] object with the starting values (or a data
#'   frame accepted by [as_band_params()], or a previous `band_fit`).
#' @param spectrum Name of the spectrum column to fit. Needed when `.data`
#'   holds more than one spectrum. Use [band_fit_batch()] to fit several.
#' @param wn_col Wavenumber column (name or position). Defaults to the column
#'   set with `tidyspec::set_spec_wn()`.
#' @param share Parameters shared across bands; see the section below.
#' @param x0_window Half-width of the window allowed around each start `x0`
#'   (in wavenumber units). `NULL` (default) lets centres move within the
#'   spectral range.
#' @param width_min,width_max Default bounds for `sigma` and `gamma`.
#' @param control A list of control options for [minpack.lm::nls.lm()], e.g.
#'   from [minpack.lm::nls.lm.control()]. Defaults to `maxiter = 1000`.
#' @param weights Optional numeric vector of weights, one per point of the
#'   spectrum (after removing missing values). Residuals are multiplied by
#'   `sqrt(weights)`.
#'
#' @return An object of class `band_fit`: a list with the fitted parameters
#'   (`params_fit`, a `band_params`), the start values (`params_start`), the
#'   parameter table (`par_table`), the data (`x`, `y`), the covariance matrix
#'   of the free parameters (`vcov`) and convergence information. Use
#'   [tidy()][tidy.band_fit], [band_summary()], [augment()][augment.band_fit],
#'   [glance()][glance.band_fit] and [autoplot()][autoplot.band_fit] to get the
#'   results.
#'
#' @seealso [band_fit_batch()] to fit many spectra, [band_guess()] for
#'   starting values.
#' @examples
#' truth <- band_params(
#'   band_voigtian("b1", x0 = 1070, sigma = 9, gamma = 4, amp = 25),
#'   band_voigtian("b2", x0 = 1130, sigma = 9, gamma = 4, amp = 22),
#'   band_voigtian("b3", x0 = 1170, sigma = 9, gamma = 4, amp = 4)
#' )
#' spec <- band_simulate(truth, x = seq(1030, 1250, by = 2), noise = 0.005, seed = 42)
#'
#' start <- band_params(
#'   band_voigtian("b1", x0 = 1065, sigma = 10, gamma = 3, amp = 20),
#'   band_voigtian("b2", x0 = 1125, sigma = 10, gamma = 3, amp = 20),
#'   band_voigtian("b3", x0 = 1175, sigma = 10, gamma = 3, amp = 5)
#' )
#' fit <- band_fit(spec, start, wn_col = "Wavenumber")
#' fit
#' band_summary(fit)
#'
#' # One sigma and one gamma for all bands
#' fit2 <- band_fit(spec, start, wn_col = "Wavenumber", share = c("sigma", "gamma"))
#' glance(fit2)
#' @export
band_fit <- function(.data, params, spectrum = NULL, wn_col = NULL,
                     share = NULL, x0_window = NULL,
                     width_min = NULL, width_max = NULL,
                     control = minpack.lm::nls.lm.control(maxiter = 1000),
                     weights = NULL) {
  call <- match.call()
  wn_col <- resolve_wn_col(.data, wn_col)
  spectrum <- resolve_spectrum(.data, spectrum, wn_col)
  xy <- spectrum_xy(.data, spectrum, wn_col)
  fit_xy(xy$x, xy$y, params, share = share, x0_window = x0_window,
         width_min = width_min, width_max = width_max, control = control,
         weights = weights, spectrum = spectrum, wn_col = wn_col, call = call)
}

fit_xy <- function(x, y, params, share = NULL, x0_window = NULL,
                   width_min = NULL, width_max = NULL, control = list(),
                   weights = NULL, spectrum = "y", wn_col = "x", call = NULL) {
  if (inherits(params, "band_fit")) params <- params$params_fit
  params <- as_band_params(params)
  if (length(x) < 3L) rlang::abort("The spectrum has fewer than 3 valid points.")
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != length(y) || any(weights < 0)) {
      rlang::abort("`weights` must be non-negative numbers, one per point of the spectrum.")
    }
    sw <- sqrt(weights)
  } else {
    sw <- 1
  }
  if (is.list(control) && is.null(control$maxiter)) control$maxiter <- 1000

  pt <- build_par_table(params, x, share = share, x0_window = x0_window,
                        width_min = width_min, width_max = width_max)
  free <- pt[!pt$fixed & !duplicated(pt$name), , drop = FALSE]
  if (!nrow(free)) rlang::abort("All parameters are fixed; nothing to fit.")
  start <- stats::setNames(free$start, free$name)

  # plain vectors for speed inside the optimiser
  base <- list(x0 = params$x0, sigma = params$sigma, gamma = params$gamma, amp = params$amp)
  row_i <- match(pt$band_id, params$band_id)
  types <- params$type
  model <- function(par) {
    v <- fill_vectors(base, pt, row_i, par)
    out <- numeric(length(x))
    for (i in seq_along(types)) {
      out <- out + band_value(types[i], x, v$x0[i], v$sigma[i], v$gamma[i], v$amp[i])
    }
    out
  }
  resid_fn <- function(par) {
    names(par) <- free$name
    r <- (y - model(par)) * sw
    r[!is.finite(r)] <- 1e10
    r
  }

  nls <- minpack.lm::nls.lm(par = start, lower = free$lower, upper = free$upper,
                            fn = resid_fn, control = control)
  par <- nls$par
  names(par) <- free$name

  fitted <- model(par)
  vc <- tryCatch({
    J <- nls$hessian # J'J from minpack
    rss <- sum(((y - fitted) * sw)^2)
    dfree <- length(y) - length(par)
    s2 <- if (dfree > 0) rss / dfree else NA_real_
    m <- solve(J) * s2
    dimnames(m) <- list(names(par), names(par))
    m
  }, error = function(e) {
    m <- matrix(NA_real_, length(par), length(par))
    dimnames(m) <- list(names(par), names(par))
    m
  })

  params_fit <- fill_params(params, pt, par)
  pt$estimate <- ifelse(pt$fixed, pt$start, par[pt$name])
  se <- sqrt(pmax(diag(vc), 0))
  pt$std.error <- ifelse(pt$fixed, NA_real_, se[pt$name])
  near <- function(a, b) is.finite(b) & abs(a - b) <= 1e-6 * pmax(1, abs(b))
  pt$at_bound <- !pt$fixed & (near(pt$estimate, pt$lower) | near(pt$estimate, pt$upper))

  converged <- nls$info %in% 1:4
  structure(list(
    params_fit = params_fit,
    params_start = params,
    par_table = tibble::as_tibble(pt),
    x = x, y = y, fitted = fitted, weights = weights,
    spectrum = spectrum, wn_col = wn_col,
    vcov = vc, nls = nls,
    converged = converged, info = nls$info, message = nls$message,
    niter = nls$niter, call = call
  ), class = "band_fit")
}

# One row per band parameter, with the name of the free parameter it maps to.
build_par_table <- function(params, x, share = NULL, x0_window = NULL,
                            width_min = NULL, width_max = NULL,
                            call = rlang::caller_env()) {
  xr <- range(x)
  span <- diff(xr)
  if (is.null(width_min)) width_min <- span * 1e-6
  if (is.null(width_max)) width_max <- span
  rows <- list()
  for (i in seq_len(nrow(params))) {
    id <- params$band_id[i]
    ty <- params$type[i]
    lo <- params$lower[[i]]
    up <- params$upper[[i]]
    fx <- params$fixed[[i]]
    for (p in .shape_params[[ty]]) {
      start <- params[[p]][i]
      dlo <- switch(p,
        x0 = if (is.null(x0_window)) xr[1] else start - x0_window,
        sigma = width_min, gamma = width_min, amp = 0)
      dup <- switch(p,
        x0 = if (is.null(x0_window)) xr[2] else start + x0_window,
        sigma = width_max, gamma = width_max, amp = Inf)
      l <- if (p %in% names(lo)) lo[[p]] else dlo
      u <- if (p %in% names(up)) up[[p]] else dup
      rows[[length(rows) + 1L]] <- data.frame(
        band_id = id, type = ty, param = p, name = paste0(p, "_", id),
        start = start, lower = l, upper = u, fixed = p %in% fx,
        shared = FALSE, stringsAsFactors = FALSE
      )
    }
  }
  pt <- do.call(rbind, rows)

  # shared parameters
  share <- normalise_share(share, params, call)
  for (p in names(share)) {
    ids <- share[[p]]
    idx <- which(pt$param == p & pt$band_id %in% ids & !pt$fixed)
    if (length(idx) < 2L) next
    nm <- if (isTRUE(attr(ids, "all"))) paste0(p, "_shared") else
      paste0(p, "_shared_", paste(ids, collapse = "_"))
    pt$name[idx] <- nm
    pt$shared[idx] <- TRUE
    pt$start[idx] <- mean(pt$start[idx])
    pt$lower[idx] <- max(pt$lower[idx])
    pt$upper[idx] <- min(pt$upper[idx])
  }

  bad <- pt$lower > pt$upper
  if (any(bad)) {
    rlang::abort(sprintf("Empty bounds (lower > upper) for: %s.",
                         paste(pt$name[bad], collapse = ", ")), call = call)
  }
  out <- !pt$fixed & (pt$start < pt$lower | pt$start > pt$upper)
  if (any(out)) {
    rlang::abort(c(
      "Start values outside their bounds:",
      stats::setNames(sprintf("%s = %s, bounds [%s, %s]", pt$name[out],
                              format(pt$start[out]), format(pt$lower[out]),
                              format(pt$upper[out])), rep("x", sum(out)))
    ), call = call)
  }
  pt
}

normalise_share <- function(share, params, call) {
  if (is.null(share) || !length(share)) return(list())
  if (is.character(share)) {
    share <- stats::setNames(lapply(share, function(p) NULL), share)
  }
  if (!is.list(share) || is.null(names(share))) {
    rlang::abort("`share` must be a character vector of parameter names or a named list.",
                 call = call)
  }
  bad <- setdiff(names(share), .all_params)
  if (length(bad)) {
    rlang::abort(sprintf("Cannot share unknown parameter(s): %s.", paste(bad, collapse = ", ")),
                 call = call)
  }
  for (p in names(share)) {
    has_p <- params$band_id[vapply(params$type, function(t) p %in% .shape_params[[t]], logical(1))]
    ids <- share[[p]]
    if (is.null(ids) || isTRUE(ids)) ids <- has_p
    ids <- as.character(ids)
    miss <- setdiff(ids, has_p)
    if (length(miss)) {
      rlang::abort(sprintf("Band(s) %s have no `%s` to share.", paste(miss, collapse = ", "), p),
                   call = call)
    }
    attr(ids, "all") <- setequal(ids, has_p)
    share[[p]] <- ids
  }
  share
}

fill_vectors <- function(base, pt, row_i, par) {
  vals <- ifelse(pt$fixed, pt$start, par[pt$name])
  for (k in seq_len(nrow(pt))) base[[pt$param[k]]][row_i[k]] <- vals[k]
  base
}

# Put the free parameter values back into a band_params table.
fill_params <- function(params, pt, par) {
  base <- list(x0 = params$x0, sigma = params$sigma, gamma = params$gamma, amp = params$amp)
  v <- fill_vectors(base, pt, match(pt$band_id, params$band_id), par)
  for (p in names(v)) params[[p]] <- v[[p]]
  params
}
