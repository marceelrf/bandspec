#' Preview bands over a spectrum
#'
#' Plots the bands in `params` (filled areas) and their sum, optionally over
#' an observed spectrum, to check initial guesses before [band_fit()].
#'
#' @param .data Either a data frame in the tidyspec layout (wavenumber column
#'   plus spectra) or a numeric vector of positions, in which case only the
#'   bands are drawn.
#' @param params A [band_params()] object, a data frame accepted by
#'   [as_band_params()], or a [band_fit()] object.
#' @param spectrum Name of the spectrum column to draw. Needed when `.data`
#'   holds more than one spectrum.
#' @param wn_col Wavenumber column (name or position). Defaults to the column
#'   set with `tidyspec::set_spec_wn()`.
#' @param show_sum Draw the sum of the bands. Default `TRUE`.
#' @param colors Optional colours for the bands: a vector with one colour per
#'   band, or a named vector (names = `band_id`, plus `"sum"` for the sum
#'   line).
#' @param xdir `"reverse"` (default, usual for wavenumbers) or `"standard"`.
#' @param n Number of points used to draw the bands when `.data` is a vector of
#'   length 2 (a range). Default 500.
#' @return A `ggplot` object. The subtitle shows the RMSE between the sum and
#'   the spectrum when one is given.
#' @examples
#' params <- band_params(
#'   band_gaussian("OH", x0 = 3400, sigma = 100, amp = 1),
#'   band_lorentzian("CH", x0 = 2900, gamma = 80, amp = 0.8),
#'   band_voigtian("CO", x0 = 1700, sigma = 50, gamma = 30, amp = 1.2)
#' )
#' band_preview(seq(400, 4000, by = 2), params)
#' band_preview(seq(400, 4000, by = 2), params, show_sum = FALSE)
#' band_preview(seq(400, 4000, by = 2), params,
#'              colors = c(OH = "blue", CH = "red", CO = "darkgreen", sum = "black"))
#' @export
band_preview <- function(.data, params, spectrum = NULL, wn_col = NULL,
                         show_sum = TRUE, colors = NULL,
                         xdir = c("reverse", "standard"), n = 500) {
  xdir <- rlang::arg_match(xdir)
  if (inherits(params, "band_fit")) params <- params$params_fit
  params <- as_band_params(params)

  obs <- NULL
  xlab <- "Wavenumber"
  if (is.data.frame(.data)) {
    wn_col <- resolve_wn_col(.data, wn_col)
    spectrum <- resolve_spectrum(.data, spectrum, wn_col)
    obs <- spectrum_xy(.data, spectrum, wn_col)
    x <- obs$x
    xlab <- wn_col
  } else if (is.numeric(.data)) {
    x <- if (length(.data) == 2L) seq(min(.data), max(.data), length.out = n) else sort(.data)
  } else {
    rlang::abort("`.data` must be a data frame in the tidyspec layout or a numeric vector.")
  }

  comps <- band_eval(params, x)
  total <- tibble::tibble(x = x, value = rowSums(band_components_matrix(params, x)))
  pal <- band_colors(params$band_id, colors)

  p <- ggplot2::ggplot()
  if (!is.null(obs)) {
    p <- p + ggplot2::geom_point(
      data = tibble::tibble(x = obs$x, y = obs$y),
      mapping = ggplot2::aes(x = .data$x, y = .data$y),
      colour = "grey35", size = 0.8, alpha = 0.7
    )
  }
  p <- p +
    ggplot2::geom_area(
      data = comps,
      mapping = ggplot2::aes(x = .data$x, y = .data$value, fill = .data$band_id),
      position = "identity", alpha = 0.35, colour = NA
    ) +
    ggplot2::geom_line(
      data = comps,
      mapping = ggplot2::aes(x = .data$x, y = .data$value, colour = .data$band_id),
      linewidth = 0.5
    ) +
    ggplot2::scale_fill_manual(values = pal$bands, name = "Band") +
    ggplot2::scale_colour_manual(values = pal$bands, name = "Band")
  if (show_sum) {
    p <- p + ggplot2::geom_line(
      data = total, mapping = ggplot2::aes(x = .data$x, y = .data$value),
      colour = pal$sum, linewidth = 0.9
    )
  }
  sub <- NULL
  if (!is.null(obs)) {
    sub <- sprintf("%s | RMSE of the sum: %s", spectrum,
                   format(sqrt(mean((obs$y - total$value)^2)), digits = 4))
  }
  p <- p + ggplot2::labs(x = xlab, y = "Intensity", subtitle = sub) +
    ggplot2::theme_minimal()
  if (xdir == "reverse") p <- p + ggplot2::scale_x_reverse()
  p
}

band_colors <- function(ids, colors = NULL) {
  sum_col <- "black"
  if (is.null(colors)) {
    cols <- viridisLite::viridis(length(ids), end = 0.9)
  } else if (!is.null(names(colors))) {
    if ("sum" %in% names(colors)) sum_col <- colors[["sum"]]
    miss <- setdiff(ids, names(colors))
    if (length(miss)) {
      rlang::abort(sprintf("`colors` has no colour for band(s): %s.", paste(miss, collapse = ", ")))
    }
    cols <- colors[ids]
  } else {
    if (length(colors) < length(ids)) {
      rlang::warn("Fewer colours than bands; recycling.")
    }
    cols <- rep_len(colors, length(ids))
  }
  list(bands = stats::setNames(unname(cols), ids), sum = sum_col)
}
