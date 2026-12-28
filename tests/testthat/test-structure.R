test_that("PH test agrees with cox.zph and detects non-PH", {
  m <- fit_correct(n = 600, seed = 61)
  res <- simulate_residuals(m$fit, nrand = 1, nsim = 0, seed = 1)
  ph <- test_ph(res)
  zph <- survival::cox.zph(survival::coxph(Surv(time, status) ~ age + trt, data = m$data))
  expect_equal(ph$table$chisq, unname(zph$table[, "chisq"]), tolerance = 0.1)
  d <- sim_cohort(800, delta_trt = -0.6, seed = 62)
  fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
  ph2 <- test_ph(simulate_residuals(fit, nrand = 1, nsim = 0, seed = 2))
  expect_lt(ph2$table$p.value[ph2$table$term == "trt"], 0.001)
})

test_that("PH test handles time-varying covariates", {
  data(heart, package = "survival")
  fit <- stpm2(Surv(start, stop, event) ~ age + surgery + transplant, data = heart, df = 3)
  ph <- test_ph(simulate_residuals(fit, id = "id", nrand = 1, nsim = 0, seed = 3))
  zph <- survival::cox.zph(survival::coxph(Surv(start, stop, event) ~ age + surgery + transplant, data = heart))
  expect_equal(ph$table$p.value, unname(zph$table[, "p"]), tolerance = 0.1)
})

test_that("tvc check finds a non-proportional effect and handles factors", {
  d <- sim_cohort(800, delta_trt = -0.6, seed = 63)
  fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
  tv <- check_tvc(simulate_residuals(fit, nrand = 1, nsim = 0, seed = 4))
  expect_lt(tv$table$p.value[tv$table$term == "trt"], 0.001)
  data(heart, package = "survival")
  fh <- stpm2(Surv(start, stop, event) ~ age + transplant, data = heart, df = 3)
  th <- check_tvc(simulate_residuals(fh, id = "id", nrand = 1, nsim = 0, seed = 5), vars = "transplant")
  expect_true(is.finite(th$table$LR))
})

test_that("functional form check finds a quadratic effect, not a linear one", {
  d <- sim_cohort(800, beta_age2 = 0.5, seed = 64)
  fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
  expect_lt(check_functional_form(simulate_residuals(fit, nrand = 1, nsim = 0, seed = 6))$p.value, 0.001)
  m <- fit_correct(n = 600, seed = 65)
  expect_gt(check_functional_form(simulate_residuals(m$fit, nrand = 1, nsim = 0, seed = 7))$p.value, 0.01)
})

test_that("baseline check flags a Weibull fit to a rise-then-fall hazard", {
  set.seed(66); n <- 800; age <- rnorm(n, 60, 10); trt <- rbinom(n, 1, .5)
  lp <- 0.04 * (age - 60) - 0.5 * trt
  tt <- 2 * (exp(-log(runif(n)) / exp(lp)) - 1)^(1 / 3); cc <- pmin(runif(n, 0, 15), 10)
  d <- data.frame(age, trt, time = pmin(tt, cc), status = as.integer(tt <= cc))
  fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 1)
  b <- check_baseline(simulate_residuals(fit, nrand = 1, nsim = 0, seed = 8), max_df = 3)
  expect_lt(b$p.value, 0.001)
  expect_gt(which.min(b$extra$AIC), 1)
})

test_that("one-step dfbeta matches leave-one-out refits", {
  m <- fit_correct(n = 300, seed = 67)
  inf <- influence_survres(simulate_residuals(m$fit, nrand = 1, nsim = 0, seed = 9), exact = 3)
  top <- inf$extra[1:3, ]
  expect_equal(top$dfbeta.age, top$exact.age, tolerance = 0.15)
  expect_equal(top$dfbeta.trt, top$exact.trt, tolerance = 0.15)
  expect_equal(nrow(inf$by_subject), 300)
})

test_that("structure plots draw", {
  d <- sim_cohort(400, beta_age2 = 0.5, delta_trt = -0.6, seed = 68)
  fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
  res <- simulate_residuals(fit, nrand = 1, nsim = 0, seed = 10)
  f <- tempfile(fileext = ".png"); grDevices::png(f)
  on.exit({grDevices::dev.off(); unlink(f)})
  expect_invisible(plot(test_ph(res)))
  expect_invisible(plot(check_tvc(res)))
  expect_invisible(plot(check_functional_form(res)))
  expect_invisible(plot(check_baseline(res, max_df = 3)))
  expect_invisible(plot(influence_survres(res)))
})
