test_that("counting-process data are aggregated to subjects", {
  data(heart, package = "survival")
  fit <- stpm2(Surv(start, stop, event) ~ age + year + surgery + transplant, data = heart, df = 3)
  res <- simulate_residuals(fit, id = "id", nrand = 3, nsim = 3, refit = TRUE, seed = 1)
  expect_equal(nrow(res$response), length(unique(heart$id)))
  expect_equal(sum(res$response$status), sum(heart$event))
  expect_equal(sum(res$coxsnell), sum(sd_predict(fit, heart, heart$stop, "cumhaz") -
                                        sd_predict(fit, heart, heart$start, "cumhaz")))
  expect_equal(dim(res$sim$time), c(103, 3))
  expect_gte(ncol(res$sim$Fsim), 2)
})

test_that("simulated paths respect each subject's rows", {
  data(heart, package = "survival")
  fit <- stpm2(Surv(start, stop, event) ~ age + surgery + transplant, data = heart, df = 3)
  resp <- sd_response(fit)
  grid <- simsurvdiag:::logH_grid(fit, heart, resp)
  set.seed(2)
  x <- simsurvdiag:::simulate_paths(fit, heart, resp, heart$id, grid, rep(Inf, 103))
  expect_true(all(x$response$time > x$response$t0))
  expect_equal(sum(x$response$status), sum(x$sub_status))
  expect_equal(length(unique(x$id)), 103)
})

test_that("plot_km labels time-varying groups as Simon-Makuch and returns O/E", {
  data(heart, package = "survival")
  fit <- stpm2(Surv(start, stop, event) ~ age + surgery + transplant, data = heart, df = 3)
  res <- simulate_residuals(fit, id = "id", nrand = 2, nsim = 0, seed = 3)
  expect_true(simsurvdiag:::varies_within(factor(heart$transplant), heart$id))
  expect_false(simsurvdiag:::varies_within(factor(heart$surgery), heart$id))
  f <- tempfile(fileext = ".png"); grDevices::png(f)
  oe <- plot_km(res, by = "transplant")
  expect_silent(plot_km(res, by = "transplant", model = TRUE))
  grDevices::dev.off(); unlink(f)
  expect_equal(sum(oe$observed), sum(heart$event))
  expect_equal(oe$ratio, c(1, 1), tolerance = 0.01)  # indicator in model: O = E by score equations
})

test_that("expected curve matches KM for a correct model", {
  m <- fit_correct(n = 1000, seed = 31)
  res <- simulate_residuals(m$fit, nrand = 1, nsim = 0, seed = 4)
  ex <- simsurvdiag:::expected_curve(res, factor(rep("All", 1000)))
  km <- survival::survfit(survival::Surv(time, status) ~ 1, data = m$data)
  s_km <- summary(km, times = c(2, 5))$surv
  s_ex <- approx(ex$time, ex$surv, xout = c(2, 5))$y
  expect_lt(max(abs(s_km - s_ex)), 0.04)
})

test_that("model band agrees with rstpm2's meansurv interval", {
  d <- sim_cohort(300, seed = 5)
  fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
  res <- simulate_residuals(fit, nsim = 0, nrand = 1)
  b <- simsurvdiag:::expected_band(res, factor(rep("All", 300)))
  k <- which.min(abs(b$time - 5))
  nd <- d; nd$time <- b$time[k]
  ms <- predict(fit, newdata = nd, type = "meansurv", se.fit = TRUE)
  expect_equal(c(b$lower[k], b$upper[k]), c(ms$lower, ms$upper), tolerance = 0.03)
})

test_that("missing id with counting-process data warns and suggests the column", {
  data(heart, package = "survival")
  fit <- stpm2(Surv(start, stop, event) ~ age + surgery + transplant, data = heart, df = 3)
  expect_warning(simulate_residuals(fit, nsim = 0, nrand = 1), "id = \"id\"")
  expect_warning(simulate_residuals(fit, nsim = 0, nrand = 1), "start exactly where another row stops")
  expect_no_warning(simulate_residuals(fit, id = "id", nsim = 0, nrand = 1))
  m <- fit_correct(n = 200, seed = 41)
  expect_no_warning(simulate_residuals(m$fit, nsim = 0, nrand = 1))
})

test_that("KM by a 10-level factor draws with a two-column legend", {
  d <- sim_cohort(600, seed = 7)
  d$region <- factor(sample(paste0("R", 1:10), 600, TRUE), levels = paste0("R", 1:10))
  fit <- stpm2(Surv(time, status) ~ age + trt + region, data = d, df = 3)
  res <- simulate_residuals(fit, nsim = 0, nrand = 1)
  f <- tempfile(fileext = ".png"); grDevices::png(f)
  oe <- plot_km(res, by = "region")
  grDevices::dev.off(); unlink(f)
  expect_equal(nrow(oe), 10)
})
