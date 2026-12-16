
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bandspec

<!-- badges: start -->
<!-- badges: end -->

**bandspec** fits sums of Gaussian, Lorentzian and Voigt bands to
spectra (infrared, Raman and others). It is the band-deconvolution
companion of [tidyspec](https://marceelrf.github.io/tidyspec): all
pre-processing (smoothing, baseline, normalisation, cutting the region)
is done with tidyspec, and bandspec takes its output as it is, one
wavenumber column plus one column per spectrum.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("marceelrf/bandspec")
```

## Workflow

``` r
library(tidyspec)
library(bandspec)

set_spec_wn("Wavenumber")

# 1. Pre-process with tidyspec
region <- CoHAspec |>
  spec_smooth_sga() |>
  spec_blc_rollingBall(Wn_min = 1030, Wn_max = 1285, ws = 10, wm = 50) |>
  spec_norm_01()

# 2. Starting bands (amp is the band area)
params <- band_params(
  band_voigtian("band_1", x0 = 1070, sigma = 10, gamma = 2,  amp = 25),
  band_voigtian("band_2", x0 = 1128, sigma = 4,  gamma = 15, amp = 30),
  band_voigtian("band_3", x0 = 1168, sigma = 1,  gamma = 10, amp = 2,
                lower = c(x0 = 1155), upper = c(x0 = 1185)),
  band_voigtian("band_4", x0 = 1234, sigma = 10, gamma = 10, amp = 2)
)
# ...or let the second derivative suggest them
# params <- band_guess(region, spectrum = "CoHA100")
# ...or place them by hand in a Shiny app
# params <- band_app(region, spectrum = "CoHA100")

# 3. Preview
band_preview(region, params, spectrum = "CoHA100")

# 4. Fit
fit <- band_fit(region, params, spectrum = "CoHA100")
autoplot(fit)

# 5. Results
band_summary(fit)  # x0, sigma, gamma, height, FWHM, area, area %
tidy(fit)          # estimates, standard errors and bounds
glance(fit)        # RMSE, R², AIC, BIC, convergence
augment(fit)       # observed, fitted, residuals and each band

# Same sigma for all bands
band_fit(region, params, spectrum = "CoHA100", share = "sigma")

# All spectra at once
fits <- band_fit_batch(region, params, warm_start = TRUE)
band_summary(fits)
autoplot(fits)
```

See `vignette("bandspec")` for a worked example.

## Conventions

- Profiles are area-normalised: `amp` is the band **area**.
- `sigma` is the Gaussian standard deviation and `gamma` the Lorentzian
  half width at half maximum (the `RcppFaddeeva::Voigt()` convention).
- The Voigt profile is computed from the Faddeeva function
  (Weideman 1994) in pure R, so `bandspec` needs no compiled code.
