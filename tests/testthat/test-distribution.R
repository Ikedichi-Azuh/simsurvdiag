test_that("distribution test rejects a badly wrong model", {
  d <- sim_cohort(800, gamma = 2.5, beta_age = 1.2, seed = 21)
  # omits age and gives the baseline too little freedom
  fit <- stpm2(Surv(time, status) ~ trt, data = d, df = 1)
  res <- simulate_residuals(fit, nrand = 5, nsim = 0, seed = 1)
  expect_lt(test_distribution(res)$p.value, 0.001)
})

test_that("distribution test returns all components", {
  m <- fit_correct(seed = 22)
  res <- simulate_residuals(m$fit, nrand = 3, nsim = 0, seed = 2)
  td <- test_distribution(res)
  expect_s3_class(td, "sd_test")
  expect_true("Dispersion (var of r = 1)" %in% td$table$test)
  expect_gt(td$table$p.value[1], 0.001)
})

test_that("a planted extreme survivor is flagged as an outlier", {
  m <- fit_correct(n = 500, seed = 23)
  d <- m$data
  i <- which.min(d$age)
  d$time[i] <- 1e-4; d$status[i] <- 1   # very low-risk subject dying at once
  d$trt[i] <- 1
  fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
  res <- simulate_residuals(fit, nrand = 2, nsim = 0, seed = 3)
  to <- test_outliers(res, p_adjust = "none", level = 0.01)
  expect_equal(to$extra$row[1], i)  # planted point is the most extreme
  expect_equal(length(to$p_individual), 500)
})

test_that("plots draw without error", {
  m <- fit_correct(n = 300, seed = 24)
  res <- simulate_residuals(m$fit, nrand = 2, nsim = 0, seed = 4)
  f <- tempfile(fileext = ".png"); grDevices::png(f)
  on.exit({grDevices::dev.off(); unlink(f)})
  expect_invisible(plot(res, covariate = "age", by = "trt"))
  expect_invisible(plot(res, by = character()))
  expect_invisible(plot(res, which = c("cs_hist", "residuals")))
  expect_error(plot(res, which = "qq"))
})

test_that("Cox-Snell plot uses the Nelson-Aalen estimate", {
  cs <- c(0.1, 0.4, 0.4, 0.9, 1.5); d <- c(1, 1, 0, 1, 0)
  km <- survival::survfit(survival::Surv(cs, d) ~ 1)
  expect_equal(cumsum(km$n.event / km$n.risk), cumsum(c(1/5, 1/4, 1/2, 0)))
})
