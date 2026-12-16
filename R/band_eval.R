#' Evaluate bands
#'
#' Computes each band and their sum at the positions `x`.
#'
#' @param params A [band_params()] object (or a data frame accepted by
#'   [as_band_params()]), or a [band_fit()] object (its fitted parameters).
#' @param x Numeric vector of positions.
#' @param format `"long"` (default): one row per position and band, with the
#'   columns `x`, `band_id` and `value`. `"wide"`: one column per band and a
#'   `.sum` column.
#' @return A tibble.
#' @examples
#' params <- band_params(
#'   band_gaussian("a", x0 = 1000, sigma = 10, amp = 1),
#'   band_lorentzian("b", x0 = 1040, gamma = 8, amp = 0.5)
#' )
#' band_eval(params, seq(950, 1100, by = 5), format = "wide")
#' @export
band_eval <- function(params, x, format = c("long", "wide")) {
  format <- rlang::arg_match(format)
  if (inherits(params, "band_fit")) params <- params$params_fit
  params <- as_band_params(params)
  comps <- band_components_matrix(params, x)
  if (format == "wide") {
    out <- tibble::as_tibble(as.data.frame(comps, check.names = FALSE))
    out <- tibble::add_column(out, x = x, .before = 1)
    out$.sum <- rowSums(comps)
    return(out)
  }
  nx <- length(x)
  tibble::tibble(
    x = rep(x, times = ncol(comps)),
    band_id = factor(rep(params$band_id, each = nx), levels = params$band_id),
    value = as.vector(comps)
  )
}

# Matrix with one column per band.
band_components_matrix <- function(params, x) {
  m <- vapply(seq_len(nrow(params)), function(i) {
    band_value(params$type[i], x, params$x0[i], params$sigma[i],
               params$gamma[i], params$amp[i])
  }, numeric(length(x)))
  m <- matrix(m, nrow = length(x))
  colnames(m) <- params$band_id
  m
}

band_value <- function(type, x, x0, sigma, gamma, amp) {
  switch(type,
    gaussian   = profile_gauss(x, x0, sigma, amp),
    lorentzian = profile_lorentz(x, x0, gamma, amp),
    voigtian   = profile_voigt(x, x0, sigma, gamma, amp)
  )
}

#' Simulate a spectrum from bands
#'
#' Builds a synthetic spectrum in the tidyspec layout, the sum of the bands in
#' `params` plus optional Gaussian noise. Useful for examples, tests and to
#' check whether a band model can be identified.
#'
#' @param params A [band_params()] object.
#' @param x Numeric vector of positions.
#' @param noise Standard deviation of the added noise. Default 0.
#' @param n Number of spectra to simulate (each with its own noise).
#' @param wn_col Name of the wavenumber column. Default `"Wavenumber"`.
#' @param prefix Prefix of the spectrum column names. Default `"spec"`.
#' @param seed Optional random seed.
#' @return A tibble with the wavenumber column and `n` spectrum columns.
#' @examples
#' params <- band_params(
#'   band_voigtian("a", x0 = 1070, sigma = 8, gamma = 4, amp = 20),
#'   band_voigtian("b", x0 = 1130, sigma = 8, gamma = 4, amp = 15)
#' )
#' sim <- band_simulate(params, x = seq(1000, 1200, by = 2), noise = 0.01, seed = 1)
#' head(sim)
#' @export
band_simulate <- function(params, x, noise = 0, n = 1, wn_col = "Wavenumber",
                          prefix = "spec", seed = NULL) {
  params <- as_band_params(params)
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
  }
  base <- rowSums(band_components_matrix(params, x))
  out <- tibble::tibble(!!wn_col := x)
  nm <- if (n == 1) prefix else paste0(prefix, "_", seq_len(n))
  for (j in seq_len(n)) out[[nm[j]]] <- base + stats::rnorm(length(x), sd = noise)
  out
}
