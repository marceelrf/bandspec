test_that("band_fit_batch fits every spectrum", {
  specs <- sim_spec(n = 3)
  b <- band_fit_batch(specs, start_params(), wn_col = "Wavenumber")
  expect_s3_class(b, "band_fit_batch")
  expect_equal(b$spectrum, c("spec_1", "spec_2", "spec_3"))
  expect_true(all(b$converged))
  expect_equal(nrow(band_summary(b)), 9)
  expect_equal(nrow(glance(b)), 3)
  expect_equal(unique(tidy(b)$spectrum), b$spectrum)
  expect_equal(nrow(augment(b)), 3 * nrow(specs))
  expect_s3_class(autoplot(b), "ggplot")
  expect_output(print(b), "3 converged")
})

test_that("band_fit_batch takes tidyselect and warm starts", {
  specs <- sim_spec(n = 3)
  b <- band_fit_batch(specs, start_params(), spectra = c(spec_1, spec_3),
                      wn_col = "Wavenumber", warm_start = TRUE, share = "sigma")
  expect_equal(b$spectrum, c("spec_1", "spec_3"))
})

test_that("band_fit_batch keeps going when one fit fails", {
  specs <- sim_spec(n = 2)
  specs$spec_2 <- NA_real_
  expect_warning(b <- band_fit_batch(specs, start_params(), wn_col = "Wavenumber"),
                 "failed")
  expect_true(is.na(b$converged[2]))
  expect_false(is.na(b$error[2]))
  expect_equal(nrow(glance(b)), 1)
})

test_that("band_guess finds the centres", {
  p <- band_params(
    band_gaussian("a", x0 = 1070, sigma = 12, amp = 25),
    band_gaussian("b", x0 = 1100, sigma = 12, amp = 12),
    band_gaussian("c", x0 = 1160, sigma = 10, amp = 15)
  )
  spec <- band_simulate(p, x = seq(1000, 1250, by = 1), noise = 0.002, seed = 3)
  g <- band_guess(spec, wn_col = "Wavenumber", type = "gaussian")
  expect_s3_class(g, "band_params")
  expect_equal(g$x0, c(1070, 1100, 1160), tolerance = 0.005)
  expect_equal(nrow(band_guess(spec, wn_col = "Wavenumber", n = 2)), 2)
  expect_true(all(band_guess(spec, wn_col = "Wavenumber", type = "lorentzian")$type == "lorentzian"))
  fit <- band_fit(spec, g, wn_col = "Wavenumber")
  expect_equal(band_summary(fit)$area, c(25, 12, 15), tolerance = 0.02)
  expect_s3_class(band_guess(spec, wn_col = "Wavenumber", plot = TRUE), "ggplot")
})

test_that("band_preview works with vectors and colours", {
  p <- band_params(
    band_gaussian("OH", x0 = 3400, sigma = 100, amp = 1),
    band_lorentzian("CH", x0 = 2900, gamma = 80, amp = 0.8),
    band_voigtian("CO", x0 = 1700, sigma = 50, gamma = 30, amp = 1.2)
  )
  x <- seq(400, 4000, by = 2)
  expect_s3_class(band_preview(x, p), "ggplot")
  expect_s3_class(band_preview(c(400, 4000), p, show_sum = FALSE), "ggplot")
  expect_s3_class(band_preview(x, p, colors = c(OH = "blue", CH = "red", CO = "green",
                                                sum = "black")), "ggplot")
  expect_warning(band_preview(x, p, colors = "red"), "recycling")
  expect_error(band_preview(x, p, colors = c(OH = "blue")), "no colour")
})

test_that("band_eval and band_simulate", {
  p <- truth_params()
  w <- band_eval(p, c(1070, 1130), format = "wide")
  expect_named(w, c("x", "b1", "b2", "b3", ".sum"))
  l <- band_eval(p, c(1070, 1130))
  expect_equal(nrow(l), 6)
  s <- band_simulate(p, x = 1:10, n = 2, wn_col = "wn", prefix = "s")
  expect_named(s, c("wn", "s_1", "s_2"))
})

test_that("the Shiny app object builds", {
  skip_if_not_installed("shiny")
  app <- bandspec:::band_app_object(sim_spec(), wn_col = "Wavenumber", params = start_params())
  expect_s3_class(app, "shiny.appobj")
})

test_that("the Shiny app adds, fits and returns bands", {
  skip_if_not_installed("shiny")
  app <- bandspec:::band_app_object(sim_spec(), wn_col = "Wavenumber")
  shiny::testServer(app, {
    session$setInputs(band_id = "b1", type = "voigtian", x0 = 1068, sigma = 10,
                      gamma = 3, amp = 20, add = 1)
    session$setInputs(band_id = "b3", type = "gaussian", x0 = 1182, sigma = 8,
                      gamma = 3, amp = 4, add = 2)
    session$setInputs(band_id = "b2", type = "voigtian", x0 = 1127, sigma = 10,
                      gamma = 3, amp = 20, add = 3)
    expect_equal(rv$bands$band_id, c("b1", "b2", "b3"))
    expect_true(is.na(rv$bands$gamma[3]))
    session$setInputs(band_id = "b3", remove = 1)
    expect_equal(rv$bands$band_id, c("b1", "b2"))
    session$setInputs(fit = 1)
    expect_s3_class(rv$fit, "band_fit")
    session$setInputs(guess = 1)
    expect_gte(nrow(rv$bands), 2)
    expect_s3_class(current_params(), "band_params")
  })
})
