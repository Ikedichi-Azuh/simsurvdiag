test_that("residuals are uniform under a correctly specified model", {
  m <- fit_correct(seed = 11)
  res <- simulate_residuals(m$fit, nrand = 5, nsim = 0, seed = 1)
  expect_s3_class(res, "survres")
  expect_equal(dim(res$u), c(600, 5))
  expect_true(all(res$u > 0 & res$u < 1))
  expect_gt(ks.test(res$u[, 1], "punif")$p.value, 0.001)
  expect_gt(test_uniformity(res)$p.value, 0.01)
})

test_that("event residuals are deterministic and censored ones vary", {
  m <- fit_correct(seed = 12)
  res <- simulate_residuals(m$fit, nrand = 3, nsim = 0, seed = 2)
  ev <- res$response$status == 1
  expect_equal(res$u[ev, 1], res$u[ev, 3])
  expect_false(isTRUE(all.equal(res$u[!ev, 1], res$u[!ev, 3])))
  expect_true(all(res$u[!ev, 1] >= res$Fc[!ev] - 1e-12))
})

test_that("classical residuals agree with each other", {
  m <- fit_correct(seed = 13)
  res <- simulate_residuals(m$fit, nrand = 1, nsim = 0, seed = 3)
  expect_equal(res$martingale, res$response$status - res$coxsnell)
  expect_equal(sign(res$deviance), sign(res$martingale))
  expect_equal(residuals(res, "coxsnell"), -log(1 - res$Fc))
})

test_that("sd_simulate reproduces the fitted survival curve", {
  m <- fit_correct(n = 400, seed = 14)
  set.seed(4)
  Ts <- sd_simulate(m$fit, nsim = 50, newdata = m$data)
  expect_equal(dim(Ts), c(400, 50))
  for (tt in c(1, 3, 6)) {
    emp <- mean(Ts > tt)
    mod <- mean(sd_predict(m$fit, m$data, times = tt, type = "surv"))
    expect_lt(abs(emp - mod), 0.015)
  }
})

test_that("delayed entry is handled", {
  d <- sim_cohort(800, seed = 15)
  d$t0 <- runif(nrow(d), 0, 0.5) * d$time
  fit <- stpm2(Surv(t0, time, status) ~ age + trt, data = d, df = 3)
  resp <- sd_response(fit)
  expect_equal(resp$t0, d$t0)
  res <- simulate_residuals(fit, nrand = 3, nsim = 0, seed = 5)
  expect_true(all(res$u > 0 & res$u < 1))
  set.seed(6)
  Ts <- sd_simulate(fit, nsim = 2, newdata = d, t0 = d$t0)
  expect_true(all(Ts >= d$t0 * (1 - 1e-6)))
})

test_that("simulation and refit produce a parametric bootstrap null", {
  m <- fit_correct(n = 300, seed = 16)
  res <- simulate_residuals(m$fit, nrand = 2, nsim = 5, refit = TRUE, seed = 7)
  expect_equal(dim(res$sim$time), c(300, 5))
  expect_true(all(res$sim$status %in% c(0, 1)))
  expect_equal(nrow(res$sim$Fsim), 300)
  expect_gte(ncol(res$sim$Fsim), 4)
  expect_match(test_uniformity(res)$details$note, "refitted")
})

test_that("censoring draws respect entry times and the observed range", {
  resp <- data.frame(t0 = 0, time = c(1, 2, 3, 4, 5), status = c(0, 1, 0, 1, 0))
  set.seed(8)
  cc <- simsurvdiag:::draw_censoring(resp, 1000, t0 = 2.5)
  expect_true(all(cc > 2.5))
  expect_true(all(cc <= 5))
})

test_that("Cauchy combination behaves", {
  expect_equal(simsurvdiag:::cauchy_combine(rep(0.3, 4)), 0.3, tolerance = 1e-8)
  expect_lt(simsurvdiag:::cauchy_combine(c(1e-6, 0.5)), 1e-4)
  expect_true(is.na(simsurvdiag:::cauchy_combine(numeric())))
})

test_that("recurrent-event data are refused instead of giving wrong residuals", {
  b <- survival::bladder2
  f <- rstpm2::stpm2(Surv(start, stop, event) ~ rx + number, data = b, df = 2)
  expect_error(simulate_residuals(f, id = "id", nsim = 0), "more than one event")
})
