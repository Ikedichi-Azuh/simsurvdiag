test_that("coxph fits: predictions match survfit and the PH test matches cox.zph", {
  d <- sim_cohort(300, seed = 1)
  f <- survival::coxph(survival::Surv(time, status) ~ age + trt, data = d)
  sf <- survival::survfit(f, newdata = d[1:3, ])
  expect_equal(as.numeric(summary(sf, times = 2)$cumhaz), sd_predict(f, d[1:3, ], times = 2, type = "cumhaz"),
               tolerance = 1e-6)
  r <- simulate_residuals(f, nsim = 9, seed = 1, progress = FALSE)
  expect_equal(r$nfail, 0)
  ph <- test_ph(r)
  z <- survival::cox.zph(f, transform = "km")$table
  expect_equal(ph$table$chisq, as.numeric(z[, "chisq"]), tolerance = 0.1)
  dx <- diagnose(r)
  expect_s3_class(dx, "sd_diagnosis")
  pdf(NULL); on.exit(grDevices::dev.off()); expect_no_error(plot(r))
})

test_that("flexsurv fits: predictions match summary() and diagnostics run", {
  skip_if_not_installed("flexsurv")
  d <- sim_cohort(300, seed = 1)
  f <- flexsurv::flexsurvreg(survival::Surv(time, status) ~ age + trt, data = d, dist = "weibull")
  s <- summary(f, newdata = d[1:3, ], t = 2, type = "cumhaz", ci = FALSE)
  expect_equal(unname(sapply(s, function(z) z$est)), sd_predict(f, d[1:3, ], times = 2, type = "cumhaz"),
               tolerance = 1e-8)
  sp <- flexsurv::flexsurvspline(survival::Surv(time, status) ~ age + trt, data = d, k = 1)
  s2 <- summary(sp, newdata = d[1:3, ], t = 2, type = "hazard", ci = FALSE)
  expect_equal(unname(sapply(s2, function(z) z$est)), sd_predict(sp, d[1:3, ], times = 2, type = "hazard"),
               tolerance = 1e-8)
  r <- simulate_residuals(f, nsim = 9, seed = 1, progress = FALSE)
  expect_equal(r$nfail, 0)
  dx <- diagnose(r)
  expect_true(all(c("1", "6", "7", "9", "15") %in% dx$summary$diagnostic))
  b <- check_baseline(r)
  expect_true("weibull" %in% b$extra$model || "weibull.quiet" %in% b$extra$model)
  pdf(NULL); on.exit(grDevices::dev.off()); expect_no_error(plot(r)); expect_no_error(plot(b))
})
