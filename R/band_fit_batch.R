#' Fit bands to many spectra
#'
#' Fits the same band model to several spectra of a tidyspec data frame, one
#' [band_fit()] per spectrum.
#'
#' @inheritParams band_fit
#' @param spectra Spectra to fit, as a tidyselect expression (e.g.
#'   `c(CoHA50, CoHA100)` or `starts_with("CoHA")`). Default: every numeric
#'   column except the wavenumber column.
#' @param warm_start If `TRUE`, each spectrum starts from the result of the
#'   previous one (in the order of `spectra`), which helps for series that
#'   change gradually (time, temperature, concentration). Default `FALSE`:
#'   all spectra start from `params`.
#' @param ... Further arguments passed to [band_fit()] (`share`, `x0_window`,
#'   `width_min`, `width_max`, `control`).
#' @param .progress Show a progress bar. Default `FALSE`.
#' @return A tibble of class `band_fit_batch` with one row per spectrum and
#'   the columns `spectrum`, `fit` (list of `band_fit` objects, or `NULL` when
#'   the fit failed), `converged` and `error`. [tidy()][tidy.band_fit_batch],
#'   [glance()][glance.band_fit_batch], [augment()][augment.band_fit_batch],
#'   [band_summary()] and [autoplot()][autoplot.band_fit_batch] bind the
#'   results of all spectra with a `spectrum` column.
#' @examples
#' truth <- band_params(
#'   band_gaussian("b1", x0 = 1070, sigma = 12, amp = 25),
#'   band_gaussian("b2", x0 = 1130, sigma = 12, amp = 20)
#' )
#' specs <- band_simulate(truth, x = seq(1000, 1200, by = 2), noise = 0.01,
#'                        n = 3, seed = 1)
#' fits <- band_fit_batch(specs, truth, wn_col = "Wavenumber")
#' fits
#' band_summary(fits)
#' glance(fits)
#' @export
band_fit_batch <- function(.data, params, spectra = NULL, wn_col = NULL,
                           warm_start = FALSE, ..., .progress = FALSE) {
  wn_col <- resolve_wn_col(.data, wn_col)
  sp_expr <- rlang::enquo(spectra)
  if (rlang::quo_is_null(sp_expr)) {
    cols <- spectrum_cols(.data, wn_col)
  } else {
    pos <- tidyselect::eval_select(sp_expr, .data)
    cols <- setdiff(names(pos), wn_col)
  }
  if (!length(cols)) rlang::abort("No spectra selected.")
  start <- params
  fits <- vector("list", length(cols))
  errs <- rep(NA_character_, length(cols))
  pb <- if (.progress) utils::txtProgressBar(min = 0, max = length(cols), style = 3) else NULL
  for (j in seq_along(cols)) {
    res <- tryCatch(
      band_fit(.data, start, spectrum = cols[j], wn_col = wn_col, ...),
      error = function(e) e
    )
    if (inherits(res, "error")) {
      errs[j] <- conditionMessage(res)
    } else {
      fits[[j]] <- res
      if (warm_start && res$converged) start <- res$params_fit
    }
    if (!is.null(pb)) utils::setTxtProgressBar(pb, j)
  }
  if (!is.null(pb)) close(pb)
  if (any(!is.na(errs))) {
    rlang::warn(sprintf("The fit failed for %d spectrum/spectra: %s. See the `error` column.",
                        sum(!is.na(errs)), paste(cols[!is.na(errs)], collapse = ", ")))
  }
  out <- tibble::tibble(
    spectrum = cols,
    fit = fits,
    converged = vapply(fits, function(f) if (is.null(f)) NA else f$converged, logical(1)),
    error = errs
  )
  tibble::new_tibble(out, class = "band_fit_batch")
}

ok_fits <- function(x) {
  keep <- !vapply(x$fit, is.null, logical(1))
  stats::setNames(x$fit[keep], x$spectrum[keep])
}

bind_by_spectrum <- function(x, fun, ...) {
  fits <- ok_fits(x)
  dplyr::bind_rows(lapply(names(fits), function(s) {
    out <- fun(fits[[s]], ...)
    out <- out[setdiff(names(out), "spectrum")]
    tibble::add_column(out, spectrum = s, .before = 1)
  }))
}

#' @rdname band_fit_batch
#' @param x A `band_fit_batch` object.
#' @method tidy band_fit_batch
#' @export
tidy.band_fit_batch <- function(x, ...) bind_by_spectrum(x, tidy.band_fit, ...)

#' @rdname band_fit_batch
#' @method glance band_fit_batch
#' @export
glance.band_fit_batch <- function(x, ...) bind_by_spectrum(x, glance.band_fit)

#' @rdname band_fit_batch
#' @method augment band_fit_batch
#' @export
augment.band_fit_batch <- function(x, ...) bind_by_spectrum(x, augment.band_fit, ...)

#' @export
band_summary.band_fit_batch <- function(x, ...) bind_by_spectrum(x, band_summary.band_fit)

#' @rdname band_fit_batch
#' @param object A `band_fit_batch` object.
#' @param residuals Show the residual panels. Default `FALSE`.
#' @param colors Optional band colours, as in [band_preview()].
#' @param xdir `"reverse"` (default) or `"standard"`.
#' @method autoplot band_fit_batch
#' @export
autoplot.band_fit_batch <- function(object, residuals = FALSE, colors = NULL,
                                    xdir = c("reverse", "standard"), ...) {
  xdir <- rlang::arg_match(xdir)
  plot_fit_data(unname(ok_fits(object)), residuals = residuals, colors = colors, xdir = xdir)
}

#' @export
print.band_fit_batch <- function(x, ...) {
  cat(sprintf("<band_fit_batch> %d spectra, %d converged, %d failed\n",
              nrow(x), sum(x$converged %in% TRUE), sum(!is.na(x$error))))
  print(tibble::as_tibble(x), ...)
  invisible(x)
}
