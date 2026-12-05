test_that("a correct model is well calibrated", {
  m <- fit_correct(n = 800, seed = 51)
  res <- simulate_residuals(m$fit, nrand = 1, nsim = 0, seed = 1)
  cs <- calibrate_survival(res)
  expect_equal(nrow(cs$table), 3)
  expect_true(all(cs$table$ICI < 0.03))
  expect_gt(cs$p.value, 0.01)
  ch <- calibrate_cumhaz(res)
  expect_gt(ch$p.value, 0.01)
  expect_equal(sum(ch$table$observed), sum(m$data$status))
  expect_equal(sum(ch$table$expected), sum(res$coxsnell), tolerance = 1e-6)
})

test_that("calibration detects a misspecified model", {
  d <- sim_cohort(1000, beta_age2 = 0.5, delta_trt = -0.6, seed = 2)
  fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
  res <- simulate_residuals(fit, nrand = 1, nsim = 0, seed = 2)
  expect_lt(calibrate_survival(res)$p.value, 0.01)
  expect_lt(calibrate_cumhaz(res)$p.value, 0.01)
})

test_that("concordance matches survival::concordance for a PH fit", {
  m <- fit_correct(n = 500, seed = 53)
  res <- simulate_residuals(m$fit, nrand = 1, nsim = 0, seed = 3)
  ci <- concordance_index(res)
  ref <- survival::concordance(survival::coxph(Surv(time, status) ~ age + trt, data = m$data))$concordance
  expect_equal(ci$table$estimate[1], ref, tolerance = 0.01)
  expect_true(all(ci$table$lower < ci$table$estimate & ci$table$estimate < ci$table$upper))
})

test_that("calibration plots draw", {
  m <- fit_correct(n = 300, seed = 54)
  res <- simulate_residuals(m$fit, nrand = 1, nsim = 0, seed = 4)
  f <- tempfile(fileext = ".png"); grDevices::png(f)
  on.exit({grDevices::dev.off(); unlink(f)})
  expect_invisible(plot(calibrate_survival(res, times = 3)))
  expect_invisible(plot(calibrate_cumhaz(res)))
})
