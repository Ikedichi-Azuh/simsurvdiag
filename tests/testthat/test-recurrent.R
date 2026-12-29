rec_fit <- function(n = 200, seed = 1, dist = "Gamma", ...) {
  d <- sim_recurrent(n, frailty_var = 0.6, frailty_dist = if (dist == "Gamma") "gamma" else "lognormal",
                     seed = seed, ...)
  list(data = d, fit = rstpm2::stpm2(Surv(start, stop, event) ~ age + trt, data = d, df = 3,
                                     cluster = "id", RandDist = dist, recurrent = TRUE))
}

test_that("recurrent residuals are per interval and pass for a correct model", {
  m <- rec_fit()
  res <- simulate_residuals(m$fit, nsim = 19, nrand = 5, seed = 1)
  expect_true(res$recurrent)
  expect_equal(nrow(res$u), nrow(m$data))
  expect_equal(length(res$sim$Flist), 19)
  expect_gt(test_uniformity(res)$p.value, 0.05)
  expect_output(print(res), "Recurrent events")
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(res))
})

test_that("LogN predictive residuals match a brute-force integral", {
  th <- 0.7; N <- 2; A <- 1.3; dH <- 0.4
  f <- function(b) dnorm(b, 0, sqrt(th)) * exp(N * b - exp(b) * A)
  num <- integrate(function(b) f(b) * exp(-exp(b) * dH), -Inf, Inf)$value
  den <- integrate(f, -Inf, Inf)$value
  expect_equal(logn_predictive(N, A, dH, th), num / den, tolerance = 1e-6)
})

test_that("simulated histories keep each subject's cumulative hazard", {
  m <- rec_fit(n = 80, seed = 2)
  resp <- sd_response(m$fit)
  grid <- logH_grid(m$fit, m$data, resp)
  set.seed(1)
  x <- simulate_recurrent(m$fit, m$data, resp, m$data$id, grid)
  rows <- attr(x$data, "sd_rows")
  Hs <- grid_H(grid, rows, x$response$time) - grid_H(grid, rows, x$response$t0)
  Ho <- grid_H(grid, seq_len(nrow(m$data)), resp$time) - grid_H(grid, seq_len(nrow(m$data)), resp$t0)
  expect_equal(as.numeric(tapply(Hs, x$subj, sum)), as.numeric(tapply(Ho, m$data$id, sum)), tolerance = 1e-8)
})

test_that("a missing frailty is detected and diagnose() adapts", {
  m <- rec_fit(n = 200, seed = 3)
  f0 <- rstpm2::stpm2(Surv(start, stop, event) ~ age + trt, data = m$data, df = 3)
  r0 <- simulate_residuals(f0, id = "id", nsim = 0, nrand = 5, seed = 1)
  expect_true(r0$recurrent)
  expect_lt(test_cluster(r0, r0$subject)$p.value, 0.05)
  dx <- diagnose(r0)
  expect_false(any(c(4, 16) %in% dx$summary$diagnostic))
  expect_equal(dx$summary$result[dx$summary$diagnostic == 11], "FLAG")
  expect_error(calibrate_survival(r0), "recurrent")
})

test_that("frailty check runs on recurrent fits", {
  m <- rec_fit(n = 150, seed = 4)
  cf <- check_frailty(simulate_residuals(m$fit, nsim = 0, nrand = 2, seed = 1), nsim = 19)
  expect_gt(cf$p.value, 0.05)
})

test_that("event dependence check runs and is quiet for a correct model", {
  m <- rec_fit(n = 150, seed = 6)
  d2 <- survival::survSplit(Surv(start, stop, event) ~ ., data = m$data, cut = seq(0.5, 5, by = 0.5))
  d2 <- d2[d2$stop - d2$start > 1e-6, ]
  f <- rstpm2::stpm2(Surv(start, stop, event) ~ age + trt, data = d2, df = 3, cluster = "id",
                     RandDist = "Gamma", recurrent = TRUE)
  ed <- check_event_dependence(simulate_residuals(f, nsim = 0, nrand = 3, seed = 1))
  expect_s3_class(ed, "sd_eventdep")
  expect_gt(ed$p.value, 0.01)
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(ed))
})
