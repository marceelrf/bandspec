test_that("band_fit recovers the simulated bands", {
  spec <- sim_spec()
  fit <- band_fit(spec, start_params(), wn_col = "Wavenumber")
  expect_s3_class(fit, "band_fit")
  expect_true(fit$converged)
  s <- band_summary(fit)
  expect_equal(s$x0, c(1070, 1130, 1180), tolerance = 1e-3)
  expect_equal(s$area, c(25, 22, 5), tolerance = 0.05)
  expect_equal(sum(s$area_pct), 100)
  expect_output(print(fit), "Converged")
})

test_that("wn_col by position and spectrum selection work", {
  spec <- sim_spec(n = 2)
  expect_error(band_fit(spec, start_params(), wn_col = 1), "spectrum")
  fit <- band_fit(spec, start_params(), spectrum = "spec_2", wn_col = 1)
  expect_equal(fit$spectrum, "spec_2")
  expect_error(band_fit(spec, start_params(), spectrum = "nope", wn_col = 1), "spectrum")
  expect_error(band_fit(spec, start_params(), wn_col = "nope"), "not found")
})

test_that("missing wn_col gives a helpful error without a tidyspec default", {
  skip_if(!is.null(bandspec:::tidyspec_default_wn()))
  expect_error(band_fit(sim_spec(), start_params()), "set_spec_wn")
})

test_that("the tidyspec default column is used", {
  skip_if_not_installed("tidyspec")
  tidyspec::set_spec_wn("Wavenumber", quiet = TRUE)
  fit <- band_fit(sim_spec(), start_params())
  expect_equal(fit$wn_col, "Wavenumber")
})

test_that("fixed parameters stay at their start value", {
  p <- start_params()
  p$fixed[[3]] <- "sigma"
  fit <- band_fit(sim_spec(), p, wn_col = "Wavenumber")
  td <- tidy(fit)
  row <- td[td$band_id == "b3" & td$term == "sigma", ]
  expect_equal(row$estimate, 8)
  expect_equal(row$status, "fixed")
  expect_true(is.na(row$std.error))
})

test_that("shared parameters get one value", {
  fit <- band_fit(sim_spec(), start_params(), wn_col = "Wavenumber", share = "sigma")
  td <- tidy(fit)
  sig <- td$estimate[td$term == "sigma"]
  expect_length(unique(sig), 1)
  expect_true(all(td$status[td$term == "sigma"] == "shared"))
  expect_equal(unique(td$name[td$term == "sigma"]), "sigma_shared")

  fit2 <- band_fit(sim_spec(), start_params(), wn_col = "Wavenumber",
                   share = list(gamma = c("b1", "b2")))
  td2 <- tidy(fit2)
  expect_equal(td2$estimate[td2$band_id == "b1" & td2$term == "gamma"],
               td2$estimate[td2$band_id == "b2" & td2$term == "gamma"])
  expect_error(band_fit(sim_spec(), start_params(), wn_col = "Wavenumber",
                        share = list(gamma = c("b1", "b3"))), "no `gamma`")
})

test_that("bounds are respected and checked", {
  p <- start_params()
  p$upper[[1]] <- c(x0 = 1066)
  fit <- band_fit(sim_spec(), p, wn_col = "Wavenumber")
  td <- tidy(fit)
  x0 <- td[td$band_id == "b1" & td$term == "x0", ]
  expect_lte(x0$estimate, 1066 + 1e-8)
  expect_true(x0$at_bound)
  expect_error(band_fit(sim_spec(), start_params(), wn_col = "Wavenumber", x0_window = 2),
               NA)
  p$upper[[1]] <- c(x0 = 1060)
  expect_error(band_fit(sim_spec(), p, wn_col = "Wavenumber"), "outside")
})

test_that("tidy, glance, augment and friends", {
  fit <- band_fit(sim_spec(), start_params(), wn_col = "Wavenumber")
  td <- tidy(fit, conf.int = TRUE)
  expect_true(all(c("estimate", "std.error", "conf.low", "conf.high") %in% names(td)))
  expect_equal(nrow(td), 4 + 4 + 3)
  g <- glance(fit)
  expect_equal(nrow(g), 1)
  expect_equal(g$n_par, 11)
  expect_gt(g$r_squared, 0.99)
  a <- augment(fit)
  expect_named(a, c("Wavenumber", ".observed", ".fitted", ".resid", "b1", "b2", "b3"))
  expect_equal(a$.fitted, a$b1 + a$b2 + a$b3)
  expect_equal(predict(fit), fitted(fit))
  expect_equal(predict(fit, newdata = c(1070, 1130)),
               predict(fit, newdata = data.frame(Wavenumber = c(1070, 1130))))
  expect_equal(residuals(fit), a$.resid)
  expect_length(coef(fit), 11)
  expect_s3_class(logLik(fit), "logLik")
  expect_equal(AIC(fit), g$aic)
  comps <- band_components(fit)
  expect_named(comps, c("Wavenumber", "band_id", "value"))
  expect_s3_class(as_band_params(fit), "band_params")
})

test_that("a fit can start from another fit", {
  fit <- band_fit(sim_spec(), start_params(), wn_col = "Wavenumber")
  fit2 <- band_fit(sim_spec(seed = 2), fit, wn_col = "Wavenumber")
  expect_true(fit2$converged)
})

test_that("weights are used", {
  spec <- sim_spec()
  w <- rep(1, nrow(spec))
  f1 <- band_fit(spec, start_params(), wn_col = "Wavenumber")
  f2 <- band_fit(spec, start_params(), wn_col = "Wavenumber", weights = w)
  expect_equal(coef(f1), coef(f2), tolerance = 1e-6)
  expect_error(band_fit(spec, start_params(), wn_col = "Wavenumber", weights = 1:3),
               "weights")
})

test_that("plots are ggplot objects", {
  fit <- band_fit(sim_spec(), start_params(), wn_col = "Wavenumber")
  expect_s3_class(autoplot(fit), "ggplot")
  expect_s3_class(autoplot(fit, residuals = FALSE, xdir = "standard"), "ggplot")
  expect_s3_class(band_preview(sim_spec(), start_params(), wn_col = "Wavenumber"), "ggplot")
})
