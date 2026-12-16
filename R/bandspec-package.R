#' bandspec: Band Deconvolution of Spectra in the tidyspec Format
#'
#' bandspec fits sums of Gaussian, Lorentzian and Voigt bands to spectra
#' pre-processed with tidyspec. Spectra come in the tidyspec layout: one
#' wavenumber column plus one column per spectrum. bandspec does no
#' pre-processing of its own.
#'
#' A typical workflow:
#' 1. Pre-process and cut the region with tidyspec.
#' 2. Define starting bands with [band_params()] and [band_voigtian()],
#'    [band_gaussian()] or [band_lorentzian()], or get them from
#'    [band_guess()] or [band_app()].
#' 3. Check them with [band_preview()].
#' 4. Fit with [band_fit()] (one spectrum) or [band_fit_batch()] (many).
#' 5. Get results with [band_summary()], `tidy()`, `glance()`, `augment()`
#'    and `autoplot()`.
#'
#' @section Wavenumber column:
#' Functions take a `wn_col` argument (name or position). When it is `NULL`
#' the default defined with `tidyspec::set_spec_wn()` is used.
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom generics tidy glance augment
#' @export
generics::tidy

#' @export
generics::glance

#' @export
generics::augment

#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot

#' @importFrom stats coef fitted residuals predict vcov nobs logLik
#' @importFrom rlang :=
NULL

utils::globalVariables(".data")
