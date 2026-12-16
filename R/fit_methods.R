# Methods for band_fit ----------------------------------------------------------

#' @export
print.band_fit <- function(x, ...) {
  g <- glance.band_fit(x)
  cat(sprintf("<band_fit> %s: %d band%s, %d free parameter%s, %d points\n",
              x$spectrum, nrow(x$params_fit), if (nrow(x$params_fit) == 1) "" else "s",
              g$n_par, if (g$n_par == 1) "" else "s", g$n))
  cat(sprintf("%s after %d iterations: %s\n",
              if (x$converged) "Converged" else "NOT converged", x$niter, x$message))
  cat(sprintf("RMSE = %s, R^2 = %s\n", format(g$rmse, digits = 4),
              format(g$r_squared, digits = 5)))
  nb <- sum(x$par_table$at_bound)
  if (nb) {
    cat(sprintf("Parameters at a bound: %s\n",
                paste(unique(x$par_table$name[x$par_table$at_bound]), collapse = ", ")))
  }
  cat("\n")
  print(band_summary(x), ...)
  invisible(x)
}

#' Summary table of fitted bands
#'
#' One row per band with the fitted parameters and derived quantities:
#' height (value at the centre), full width at half maximum (FWHM), area and
#' the percentage of the total area.
#'
#' The FWHM is \eqn{2\sqrt{2\ln 2}\,\sigma} for Gaussian bands, \eqn{2\gamma}
#' for Lorentzian bands and the Olivero & Longbothum (1977) approximation
#' \eqn{0.5346 f_L + \sqrt{0.2166 f_L^2 + f_G^2}} for Voigt bands (error about
#' 0.02 %). Since the profiles are area-normalised, the area is `amp`.
#'
#' @param x A [band_fit()] object, a [band_fit_batch()] result, or a
#'   [band_params()] object.
#' @param ... Not used.
#' @return A tibble with `band_id`, `type`, `x0`, `sigma`, `gamma`, `amp`,
#'   `height`, `fwhm`, `area` and `area_pct` (and `spectrum` for batch fits).
#' @references Olivero, J. J., & Longbothum, R. L. (1977). Empirical fits to
#'   the Voigt line width: A brief review. *Journal of Quantitative
#'   Spectroscopy and Radiative Transfer*, 17(2), 233-236.
#'   \doi{10.1016/0022-4073(77)90161-3}
#' @export
band_summary <- function(x, ...) UseMethod("band_summary")

#' @export
band_summary.band_fit <- function(x, ...) band_summary.band_params(x$params_fit)

#' @export
band_summary.band_params <- function(x, ...) {
  out <- tibble::as_tibble(x)[c("band_id", "type", .all_params)]
  out$height <- band_height(out$type, out$sigma, out$gamma, out$amp)
  out$fwhm <- band_fwhm(out$type, out$sigma, out$gamma)
  out$area <- out$amp
  tot <- sum(out$area)
  out$area_pct <- if (tot > 0) 100 * out$area / tot else NA_real_
  out
}

#' @export
band_summary.data.frame <- function(x, ...) band_summary.band_params(as_band_params(x))

#' Tidy a band fit
#'
#' One row per band parameter, with its estimate, standard error and bounds.
#'
#' Standard errors come from the Jacobian at the solution and are `NA` for
#' fixed parameters. They are only approximate for parameters at a bound
#' (column `at_bound`). Shared parameters appear once per band with the same
#' estimate; `name` holds the name of the fitted (free) parameter.
#'
#' @param x A [band_fit()] object.
#' @param conf.int Add a Wald confidence interval. Default `FALSE`.
#' @param conf.level Confidence level. Default 0.95.
#' @param ... Not used.
#' @return A tibble with `band_id`, `type`, `term`, `estimate`, `std.error`,
#'   `lower`, `upper`, `status` (`"free"`, `"fixed"` or `"shared"`), `name`
#'   and `at_bound`, plus `conf.low`/`conf.high` when `conf.int = TRUE`.
#' @method tidy band_fit
#' @export
tidy.band_fit <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  pt <- x$par_table
  out <- tibble::tibble(
    band_id = pt$band_id, type = pt$type, term = pt$param,
    estimate = pt$estimate, std.error = pt$std.error,
    lower = pt$lower, upper = pt$upper,
    status = ifelse(pt$fixed, "fixed", ifelse(pt$shared, "shared", "free")),
    name = pt$name, at_bound = pt$at_bound
  )
  if (conf.int) {
    dfree <- length(x$y) - length(x$nls$par)
    q <- if (dfree > 0) stats::qt(1 - (1 - conf.level) / 2, dfree) else NA_real_
    out$conf.low <- out$estimate - q * out$std.error
    out$conf.high <- out$estimate + q * out$std.error
  }
  out
}

#' Model statistics of a band fit
#'
#' @param x A [band_fit()] object.
#' @param ... Not used.
#' @return A one-row tibble with `spectrum`, `n_bands`, `n` (points), `n_par`
#'   (free parameters), `rss`, `rmse`, `r_squared`, `aic`, `bic`,
#'   `converged`, `niter` and `message`.
#' @method glance band_fit
#' @export
glance.band_fit <- function(x, ...) {
  w <- if (is.null(x$weights)) rep(1, length(x$y)) else x$weights
  r <- x$y - x$fitted
  rss <- sum(w * r^2)
  n <- length(x$y)
  k <- length(x$nls$par)
  tss <- sum(w * (x$y - stats::weighted.mean(x$y, w))^2)
  # Gaussian log-likelihood with the variance estimated by ML
  ll <- -n / 2 * (log(2 * pi) + log(rss / n) + 1)
  tibble::tibble(
    spectrum = x$spectrum, n_bands = nrow(x$params_fit), n = n, n_par = k,
    rss = rss, rmse = sqrt(rss / n), r_squared = 1 - rss / tss,
    aic = -2 * ll + 2 * (k + 1), bic = -2 * ll + log(n) * (k + 1),
    converged = x$converged, niter = x$niter, message = x$message
  )
}

#' Fitted values, residuals and band components
#'
#' `augment()` gives one row per point of the spectrum with the observed and
#' fitted values, the residuals and, with `components = TRUE`, one column per
#' band. `band_components()` gives the bands in long format, handy for
#' plotting.
#'
#' @param x A [band_fit()] object.
#' @param components Add one column per band. Default `TRUE`.
#' @param ... Not used.
#' @return A tibble. `augment()`: the wavenumber column (named as in the data),
#'   `.observed`, `.fitted`, `.resid` and the band columns. `band_components()`:
#'   wavenumber, `band_id` and `value`.
#' @method augment band_fit
#' @export
augment.band_fit <- function(x, components = TRUE, ...) {
  out <- tibble::tibble(!!x$wn_col := x$x, .observed = x$y,
                        .fitted = x$fitted, .resid = x$y - x$fitted)
  if (components) {
    comps <- band_components_matrix(x$params_fit, x$x)
    for (j in seq_len(ncol(comps))) out[[colnames(comps)[j]]] <- comps[, j]
  }
  out
}

#' @rdname augment.band_fit
#' @export
band_components <- function(x) {
  if (!inherits(x, "band_fit")) rlang::abort("`x` must be a band_fit object.")
  out <- band_eval(x$params_fit, x$x)
  names(out)[1] <- x$wn_col
  out
}

#' @export
coef.band_fit <- function(object, ...) {
  pt <- object$par_table
  stats::setNames(pt$estimate, paste0(pt$param, "_", pt$band_id))
}

#' @export
vcov.band_fit <- function(object, ...) object$vcov

#' @export
fitted.band_fit <- function(object, ...) object$fitted

#' @export
residuals.band_fit <- function(object, ...) object$y - object$fitted

#' @export
nobs.band_fit <- function(object, ...) length(object$y)

#' @export
logLik.band_fit <- function(object, ...) {
  rss <- sum((object$y - object$fitted)^2)
  n <- length(object$y)
  val <- -n / 2 * (log(2 * pi) + log(rss / n) + 1)
  structure(val, df = length(object$nls$par) + 1L, nobs = n, class = "logLik")
}

#' Predict from a band fit
#'
#' @param object A [band_fit()] object.
#' @param newdata Optional numeric vector of positions, or a data frame with
#'   the wavenumber column used in the fit. Defaults to the fitted positions.
#' @param ... Not used.
#' @return Numeric vector with the sum of the fitted bands.
#' @export
predict.band_fit <- function(object, newdata = NULL, ...) {
  x <- if (is.null(newdata)) object$x else if (is.data.frame(newdata)) newdata[[object$wn_col]] else newdata
  rowSums(band_components_matrix(object$params_fit, x))
}

#' @export
as_band_params.band_fit <- function(x, ...) x$params_fit

#' Plot a band fit
#'
#' Observed spectrum (points), fitted bands (filled areas), their sum (line)
#' and, in a lower panel, the residuals.
#'
#' @param object A [band_fit()] object or a [band_fit_batch()] result.
#' @param residuals Show the residual panel. Default `TRUE`.
#' @param colors Optional band colours, as in [band_preview()].
#' @param xdir `"reverse"` (default) or `"standard"`.
#' @param ... Not used.
#' @return A `ggplot` object.
#' @method autoplot band_fit
#' @export
autoplot.band_fit <- function(object, residuals = TRUE, colors = NULL,
                              xdir = c("reverse", "standard"), ...) {
  xdir <- rlang::arg_match(xdir)
  plot_fit_data(list(object), residuals = residuals, colors = colors, xdir = xdir)
}

#' @export
plot.band_fit <- function(x, ...) print(autoplot.band_fit(x, ...))

plot_fit_data <- function(fits, residuals = TRUE, colors = NULL, xdir = "reverse") {
  panel_levels <- c("Fit", "Residuals")
  obs <- comps <- tot <- res <- list()
  for (f in fits) {
    obs[[f$spectrum]] <- tibble::tibble(spectrum = f$spectrum, x = f$x, y = f$y,
                                        panel = factor("Fit", panel_levels))
    cm <- band_eval(f$params_fit, f$x)
    cm$spectrum <- f$spectrum
    cm$panel <- factor("Fit", panel_levels)
    comps[[f$spectrum]] <- cm
    tot[[f$spectrum]] <- tibble::tibble(spectrum = f$spectrum, x = f$x, y = f$fitted,
                                        panel = factor("Fit", panel_levels))
    res[[f$spectrum]] <- tibble::tibble(spectrum = f$spectrum, x = f$x, y = f$y - f$fitted,
                                        panel = factor("Residuals", panel_levels))
  }
  obs <- dplyr::bind_rows(obs)
  comps <- dplyr::bind_rows(comps)
  tot <- dplyr::bind_rows(tot)
  res <- dplyr::bind_rows(res)
  ids <- unique(unlist(lapply(fits, function(f) f$params_fit$band_id)))
  comps$band_id <- factor(as.character(comps$band_id), levels = ids)
  pal <- band_colors(ids, colors)
  wn <- fits[[1]]$wn_col

  p <- ggplot2::ggplot() +
    ggplot2::geom_area(data = comps,
                       ggplot2::aes(x = .data$x, y = .data$value, fill = .data$band_id),
                       position = "identity", alpha = 0.35, colour = NA) +
    ggplot2::geom_line(data = comps,
                       ggplot2::aes(x = .data$x, y = .data$value, colour = .data$band_id),
                       linewidth = 0.4) +
    ggplot2::geom_point(data = obs, ggplot2::aes(x = .data$x, y = .data$y),
                        colour = "grey35", size = 0.7, alpha = 0.7) +
    ggplot2::geom_line(data = tot, ggplot2::aes(x = .data$x, y = .data$y),
                       colour = pal$sum, linewidth = 0.8) +
    ggplot2::scale_fill_manual(values = pal$bands, name = "Band") +
    ggplot2::scale_colour_manual(values = pal$bands, name = "Band") +
    ggplot2::labs(x = wn, y = "Intensity") +
    ggplot2::theme_minimal()
  if (residuals) {
    p <- p +
      ggplot2::geom_hline(data = res[1, ], ggplot2::aes(yintercept = 0),
                          colour = "grey60", linetype = 2) +
      ggplot2::geom_line(data = res, ggplot2::aes(x = .data$x, y = .data$y),
                         colour = "firebrick", linewidth = 0.4)
  }
  multi <- length(fits) > 1L
  if (residuals && multi) {
    p <- p + ggplot2::facet_grid(panel ~ spectrum, scales = "free_y")
  } else if (residuals) {
    p <- p + ggplot2::facet_grid(panel ~ ., scales = "free_y") +
      ggplot2::labs(subtitle = fits[[1]]$spectrum)
  } else if (multi) {
    p <- p + ggplot2::facet_wrap(~spectrum, scales = "free_y")
  } else {
    p <- p + ggplot2::labs(subtitle = fits[[1]]$spectrum)
  }
  if (xdir == "reverse") p <- p + ggplot2::scale_x_reverse()
  p
}
