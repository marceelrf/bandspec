#' Suggest starting bands from the second derivative
#'
#' Finds band centres as local minima of the smoothed second derivative of
#' the spectrum, which also reveals shoulders and overlapped bands that do
#' not show as maxima. Widths are estimated from the distance between the
#' zero crossings around each minimum (for a Gaussian they sit at
#' \eqn{x_0 \pm \sigma}) and areas from the spectrum height at the centre.
#' The result is a starting point: check it with [band_preview()] and adjust
#' before [band_fit()].
#'
#' The derivative is computed with a Savitzky-Golay filter on the index scale
#' and divided by the squared mean spacing, so the spectrum should be roughly
#' evenly spaced (as after `tidyspec::spec_interpolate_regular()`).
#'
#' @inheritParams band_fit
#' @param n Maximum number of bands. `NULL` (default) keeps every minimum
#'   deeper than `min_depth`.
#' @param type Band type of the suggestions: `"voigtian"` (default),
#'   `"gaussian"` or `"lorentzian"`. For Voigt bands the estimated width is
#'   split equally between the Gaussian and Lorentzian parts.
#' @param window Savitzky-Golay window (odd number of points). Default: about
#'   8 % of the points, at least 9. Larger windows give fewer, more robust
#'   suggestions; smaller windows resolve closer bands but follow the noise.
#' @param order Polynomial order of the filter. Default 3.
#' @param min_depth Minimum depth of a minimum, as a fraction of the deepest
#'   one. Default 0.05.
#' @param prefix Prefix of the band ids. Default `"band_"`.
#' @param plot If `TRUE`, returns a plot of the spectrum and its second
#'   derivative with the suggested centres instead of the parameters.
#' @return A [band_params()] object (sorted by `x0`), or a `ggplot` when
#'   `plot = TRUE`. The second derivative is kept in the attribute
#'   `"second_derivative"`.
#' @examples
#' truth <- band_params(
#'   band_gaussian("a", x0 = 1070, sigma = 12, amp = 25),
#'   band_gaussian("b", x0 = 1100, sigma = 12, amp = 12),
#'   band_gaussian("c", x0 = 1160, sigma = 10, amp = 15)
#' )
#' spec <- band_simulate(truth, x = seq(1000, 1250, by = 1), noise = 0.002, seed = 3)
#' guess <- band_guess(spec, wn_col = "Wavenumber", type = "gaussian")
#' guess
#' band_guess(spec, wn_col = "Wavenumber", plot = TRUE)
#' @export
band_guess <- function(.data, spectrum = NULL, wn_col = NULL, n = NULL,
                       type = c("voigtian", "gaussian", "lorentzian"),
                       window = NULL, order = 3, min_depth = 0.1,
                       prefix = "band_", plot = FALSE) {
  type <- rlang::arg_match(type)
  wn_col <- resolve_wn_col(.data, wn_col)
  spectrum <- resolve_spectrum(.data, spectrum, wn_col)
  xy <- spectrum_xy(.data, spectrum, wn_col)
  x <- xy$x
  y <- xy$y
  m <- length(x)
  if (is.null(window)) window <- max(9L, 2L * floor(0.04 * m) + 1L)
  window <- as.integer(window)
  if (window %% 2L == 0L) window <- window + 1L
  if (window > m) rlang::abort("`window` is larger than the number of points.")
  if (order >= window) rlang::abort("`order` must be smaller than `window`.")

  dx <- mean(diff(x))
  d2 <- sg_filter(y, window, order, deriv = 2) / dx^2

  # local minima of the second derivative with negative values
  i <- which(diff(sign(diff(d2))) > 0) + 1L
  i <- i[d2[i] < 0]
  if (length(i)) {
    depth <- -d2[i]
    i <- i[depth >= min_depth * max(depth)]
  }
  # keep the deepest of minima closer than half a window
  if (length(i) > 1L) {
    kept <- integer()
    for (k in i[order(d2[i])]) {
      if (all(abs(k - kept) > window %/% 2L)) kept <- c(kept, k)
    }
    i <- kept
  }
  if (length(i) && !is.null(n)) {
    i <- i[order(d2[i])][seq_len(min(n, length(i)))]
  }
  i <- sort(i)

  bands <- lapply(seq_along(i), function(k) {
    c0 <- i[k]
    left <- c0
    while (left > 1L && d2[left] < 0) left <- left - 1L
    right <- c0
    while (right < m && d2[right] < 0) right <- right + 1L
    sig <- max((x[right] - x[left]) / 2, 2 * abs(dx))
    h <- max(y[c0], 0)
    id <- paste0(prefix, k)
    switch(type,
      gaussian = band_gaussian(id, x0 = x[c0], sigma = sig,
                               amp = h * sig * sqrt(2 * pi)),
      lorentzian = {
        g <- sig * sqrt(2 * log(2))
        band_lorentzian(id, x0 = x[c0], gamma = g, amp = h * pi * g)
      },
      voigtian = {
        s <- sig / 2
        g <- sig * sqrt(2 * log(2)) / 2
        amp <- if (h > 0) h / profile_voigt(0, 0, s, g) else 0
        band_voigtian(id, x0 = x[c0], sigma = s, gamma = g, amp = amp)
      }
    )
  })

  if (plot) {
    df <- dplyr::bind_rows(
      tibble::tibble(x = x, y = y, panel = "Spectrum"),
      tibble::tibble(x = x, y = d2, panel = "Second derivative")
    )
    df$panel <- factor(df$panel, c("Spectrum", "Second derivative"))
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::geom_line(colour = "grey25") +
      ggplot2::geom_vline(xintercept = x[i], colour = "firebrick", linetype = 2) +
      ggplot2::facet_grid(panel ~ ., scales = "free_y") +
      ggplot2::scale_x_reverse() +
      ggplot2::labs(x = wn_col, y = NULL,
                    subtitle = sprintf("%s: %d suggested centre%s", spectrum, length(i),
                                       if (length(i) == 1) "" else "s")) +
      ggplot2::theme_minimal()
    return(p)
  }

  if (!length(bands)) {
    rlang::warn("No minima found in the second derivative; try a smaller `window` or `min_depth`.")
    return(NULL)
  }
  out <- band_params(bands)
  attr(out, "second_derivative") <- tibble::tibble(!!wn_col := x, d2 = d2)
  out
}

# Savitzky-Golay filter (smoothing or derivative) on the index scale, with
# the edges handled by fitting the polynomial to the first/last window.
sg_filter <- function(y, window, order, deriv = 0) {
  m <- length(y)
  h <- (window - 1L) %/% 2L
  z <- seq(-h, h)
  A <- outer(z, 0:order, `^`)
  pinv <- solve(crossprod(A), t(A)) # (order+1) x window
  fact <- factorial(deriv)
  coef_c <- pinv[deriv + 1L, ] * fact
  out <- numeric(m)
  inner <- (h + 1L):(m - h)
  # convolution for the inner points
  for (k in seq_len(window)) {
    out[inner] <- out[inner] + coef_c[k] * y[inner + z[k]]
  }
  # edges: evaluate the derivative of the polynomial fitted to the end windows
  edge <- function(idx_window, pos) {
    b <- pinv %*% y[idx_window]
    p <- 0:order
    keep <- p >= deriv
    sum(b[keep] * factorial(p[keep]) / factorial(p[keep] - deriv) * pos^(p[keep] - deriv))
  }
  for (j in seq_len(h)) {
    out[j] <- edge(1:window, j - (h + 1L))
    out[m - j + 1L] <- edge((m - window + 1L):m, (h + 1L) - j)
  }
  out
}
