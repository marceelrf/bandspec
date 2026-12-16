test_that("band_params builds a valid table", {
  p <- start_params()
  expect_s3_class(p, "band_params")
  expect_equal(p$band_id, c("b1", "b2", "b3"))
  expect_equal(p$type, c("voigtian", "voigtian", "gaussian"))
  expect_true(is.na(p$gamma[3]))
  expect_output(print(p), "band_params")
})

test_that("constraints are stored and printed", {
  b <- band_voigtian("a", 1000, 5, 5, 1, lower = c(x0 = 990), upper = c(x0 = 1010),
                     fixed = "gamma")
  expect_equal(b$lower[[1]], c(x0 = 990))
  expect_equal(b$fixed[[1]], "gamma")
  expect_output(print(b), "x0 in \\[990, 1010\\]; gamma fixed")
})

test_that("invalid bands are refused", {
  expect_error(band_voigtian("a", 1000, -1, 5, 1), "sigma")
  expect_error(band_gaussian("a", 1000, 5, 1, lower = c(gamma = 1)), "unknown")
  expect_error(band_lorentzian("a", 1000, 5, 1, fixed = "sigma"), "cannot fix")
  expect_error(band_params(band_gaussian("a", 1, 1, 1), band_gaussian("a", 2, 1, 1)),
               "Duplicated")
  expect_error(band_gaussian(c("a", "b"), 1, 1, 1), "single")
})

test_that("data frames are converted", {
  df <- data.frame(band_id = c("OH", "CH", "CO"),
                   type = c("gaussian", "lorentzian", "voigt"),
                   x0 = c(3400, 2900, 1700), amp = c(1, 0.8, 1.2),
                   sigma = c(100, NA, 50), gamma = c(NA, 80, 30))
  p <- as_band_params(df)
  expect_s3_class(p, "band_params")
  expect_equal(p$type[3], "voigtian")
  expect_error(as_band_params(df[, -4]), "missing")
  df$sigma[1] <- NA
  expect_error(as_band_params(df), "needs a finite `sigma`")
})

test_that("band_params accepts a list (do.call style)", {
  bands <- lapply(1:3, function(i) band_gaussian(paste0("b", i), 1000 + i, 5, 1))
  expect_equal(nrow(band_params(bands)), 3)
  expect_equal(nrow(do.call(band_params, bands)), 3)
})
