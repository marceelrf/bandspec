test_that("profiles integrate to amp", {
  x <- seq(-500, 500, by = 0.01)
  expect_equal(sum(profile_gauss(x, 0, 5, amp = 3)) * 0.01, 3, tolerance = 1e-6)
  expect_equal(sum(profile_lorentz(x, 0, 0.5, amp = 2)) * 0.01, 2, tolerance = 1e-3)
  expect_equal(sum(profile_voigt(x, 0, 3, 0.5)) * 0.01, 1, tolerance = 1e-3)
})

test_that("Voigt matches the numerical convolution", {
  conv <- function(x, s, g) {
    stats::integrate(function(t) stats::dnorm(t, 0, s) * g / (pi * ((x - t)^2 + g^2)),
                     -Inf, Inf, rel.tol = 1e-12, subdivisions = 2000)$value
  }
  for (s in c(0.5, 5, 20)) for (g in c(0.05, 2, 30)) for (x in c(0, 3, 40)) {
    err <- abs(profile_voigt(x, 0, s, g) - conv(x, s, g)) / profile_voigt(0, 0, s, g)
    expect_lt(err, 1e-9)
  }
})

test_that("Voigt limits are the Gaussian and the Lorentzian", {
  x <- seq(-50, 50, by = 0.5)
  expect_equal(profile_voigt(x, 0, 5, 0), profile_gauss(x, 0, 5))
  expect_equal(profile_voigt(x, 0, 0, 5), profile_lorentz(x, 0, 5))
  expect_equal(profile_voigt(x, 0, 5, 1e-9), profile_gauss(x, 0, 5), tolerance = 1e-6)
})

test_that("FWHM formulas are right", {
  xx <- seq(-100, 100, by = 1e-3)
  for (args in list(c(5, 0.001), c(5, 3), c(0.001, 4))) {
    v <- profile_voigt(xx, 0, args[1], args[2])
    num <- diff(range(xx[v >= max(v) / 2]))
    expect_equal(bandspec:::band_fwhm("voigtian", args[1], args[2]), num, tolerance = 1e-3)
  }
  expect_equal(bandspec:::band_fwhm("gaussian", 1, NA), 2 * sqrt(2 * log(2)))
  expect_equal(bandspec:::band_fwhm("lorentzian", NA, 3), 6)
})
