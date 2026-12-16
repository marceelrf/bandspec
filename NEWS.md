# bandspec 0.1.0

First version. bandspec fits sums of bands to spectra pre-processed with
tidyspec (one wavenumber column plus one column per spectrum).

## Bands

* `band_voigtian()`, `band_gaussian()` and `band_lorentzian()` define one band;
  `band_params()` combines them into a tidy table (`band_id`, `type`, `x0`,
  `sigma`, `gamma`, `amp`). `as_band_params()` converts a plain data frame.
* Per-band bounds (`lower`, `upper`) and fixed parameters (`fixed`).
* Area-normalised profiles `profile_gauss()`, `profile_lorentz()` and
  `profile_voigt()` (`amp` is the band area). The Voigt profile uses the
  Weideman (1994) approximation of the Faddeeva function, in pure R.
* `band_eval()` evaluates bands; `band_simulate()` builds synthetic spectra.

## Preview and starting values

* `band_preview()` draws the bands and their sum over a spectrum (or over a
  vector of positions) and shows the RMSE.
* `band_guess()` suggests bands from the minima of the second derivative
  (Savitzky-Golay), with `plot = TRUE` to see the derivative.
* `band_app()` Shiny app to place bands by hand, see the second derivative,
  run a quick fit and return the bands as `band_params`.

## Fitting

* `band_fit()` builds the model from the parameter table and fits it with
  bounded Levenberg-Marquardt (`minpack.lm::nls.lm()`). Supports shared
  parameters (`share`), a window around each centre (`x0_window`), default
  width bounds and weights.
* `band_fit_batch()` fits many spectra (tidyselect), optionally with warm
  starts, and keeps going when one fit fails.

## Results

* `band_summary()`: position, widths, height, FWHM, area and area percentage.
* `tidy()`, `glance()`, `augment()` (broom style), `autoplot()` with components
  and residuals, plus `coef()`, `vcov()`, `predict()`, `fitted()`,
  `residuals()`, `logLik()`/`AIC()`/`BIC()` and `band_components()`.
