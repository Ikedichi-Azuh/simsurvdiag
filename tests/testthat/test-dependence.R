test_that("cluster and heterogeneity tests detect a shared frailty", {
  ok <- fit_correct(600, seed = 1)
  r0 <- simulate_residuals(ok$fit, nsim = 29, seed = 1)
  expect_gt(test_cluster(r0, "hospital")$p.value, 0.05)
  expect_gt(test_heterogeneity(r0, "hospital")$p.value, 0.05)
  bad <- fit_correct(600, seed = 2, frailty_var = 0.8)
  r1 <- simulate_residuals(bad$fit, nsim = 29, seed = 2)
  expect_lt(test_cluster(r1, "hospital")$p.value, 0.05)
  expect_lt(test_heterogeneity(r1, "hospital")$p.value, 0.05)
  expect_s3_class(test_cluster(r1, bad$data$hospital), "sd_cluster")
})

test_that("a frailty fit absorbs the cluster dependence", {
  d <- sim_cohort(800, frailty_var = 0.5, n_hospital = 30, seed = 3)
  fg <- rstpm2::stpm2(Surv(time, status) ~ age + trt, data = d, df = 3, cluster = d$hospital, RandDist = "Gamma")
  rg <- simulate_residuals(fg, nsim = 0, nrand = 3, seed = 3)
  expect_gt(test_cluster(rg)$p.value, 0.05)
  cf <- check_frailty(rg, nsim = 19)
  expect_s3_class(cf, "sd_frailty")
  expect_equal(nrow(cf$extra$aic), 2)
  expect_error(test_heterogeneity(rg), "already has a frailty")
})

test_that("empirical Bayes frailties match closed forms", {
  expect_equal(eb_frailty(c(0, 3), c(1, 2), "Gamma", 0.5), c((2 + 0) / (2 + 1), (2 + 3) / (2 + 2)))
  ## LogN with tiny variance is close to 1
  expect_equal(eb_frailty(3, 2, "LogN", 1e-6), 1, tolerance = 1e-3)
  gh <- gauss_hermite(20)
  expect_equal(sum(gh$w * gh$x^2), sqrt(pi) / 2, tolerance = 1e-10)
})

test_that("temporal test detects a calendar trend", {
  ok <- fit_correct(600, seed = 1)
  r0 <- simulate_residuals(ok$fit, nsim = 0, nrand = 5, seed = 1)
  expect_gt(test_temporal(r0, "entry_date", nperm = 199)$p.value, 0.05)
  bad <- fit_correct(600, seed = 2, calendar_effect = 0.8)
  r1 <- simulate_residuals(bad$fit, nsim = 0, nrand = 5, seed = 2)
  expect_lt(test_temporal(r1, "entry_date", nperm = 199)$p.value, 0.05)
})

test_that("spatial test detects a spatial field", {
  ok <- fit_correct(600, seed = 1)
  r0 <- simulate_residuals(ok$fit, nsim = 0, nrand = 5, seed = 1)
  expect_gt(test_spatial(r0, c("x", "y"), nperm = 199)$p.value, 0.05)
  bad <- fit_correct(600, seed = 5, spatial_var = 1)
  r1 <- simulate_residuals(bad$fit, nsim = 0, nrand = 5, seed = 5)
  t1 <- test_spatial(r1, c("x", "y"), nperm = 199)
  expect_lt(t1$p.value, 0.05)
  expect_equal(test_spatial(r1, as.matrix(bad$data[, c("x", "y")]), nperm = 199)$table$statistic,
               t1$table$statistic)
})

test_that("refits of a frailty fit keep the frailty", {
  d <- sim_cohort(400, frailty_var = 0.5, n_hospital = 20, seed = 8)
  fg <- rstpm2::stpm2(Surv(time, status) ~ age + trt, data = d, df = 3, cluster = d$hospital, RandDist = "Gamma")
  nf <- sd_refit(fg, sd_response(fg))
  expect_true(isTRUE(nf@frailty))
  expect_true("logtheta" %in% names(nf@fullcoef))
  m2 <- refit_call(fg, RandDist = "LogN")
  expect_true(isTRUE(m2@frailty))
})

test_that("functional form and PH checks work for frailty fits and detect misfit", {
  skip_on_cran()
  d <- sim_cohort(800, seed = 7, frailty_var = 0.5, frailty_dist = "lognormal", beta_age2 = 0.2)
  d$hosp <- as.integer(factor(d$hospital))
  f <- rstpm2::stpm2(Surv(time, status) ~ age + trt, data = d, df = 3, cluster = d$hosp, RandDist = "LogN")
  r <- simulate_residuals(f, nsim = 0, nrand = 1, seed = 1, progress = FALSE)
  expect_lt(check_functional_form(r, vars = "age")$p.value, 0.05)
  expect_true(is.finite(test_ph(r)$p.value))
})

test_that("influence works for frailty fits by leaving out each cluster", {
  skip_on_cran()
  d <- sim_cohort(400, seed = 3, frailty_var = 0.5, frailty_dist = "lognormal", n_hospital = 6)
  d$hosp <- as.integer(factor(d$hospital))
  f <- rstpm2::stpm2(Surv(time, status) ~ age + trt, data = d, df = 3, cluster = d$hosp, RandDist = "LogN")
  r <- simulate_residuals(f, nsim = 0, nrand = 1, seed = 1, progress = FALSE)
  inf <- influence_survres(r, progress = FALSE)
  expect_equal(nrow(inf$extra), 6)
  expect_true(all(is.finite(inf$extra$cook)))
  expect_true(all(inf$extra$theta_ratio > 0))
  pdf(NULL); on.exit(grDevices::dev.off()); expect_no_error(plot(inf))
})
