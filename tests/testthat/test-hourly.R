## Hourly counting-process data with a lognormal frailty, shaped like a
## typical sensor study: one row per hour, character id, quadratic and
## interaction terms, recurrent = TRUE. Every user-facing function must run.
hourly_fit <- function() {
  set.seed(11)
  rows <- lapply(1:6, function(i) {
    fu <- 600; hrs <- 0:(fu - 1)
    hl <- as.numeric(scale(sin(2 * pi * hrs / 24) + rnorm(fu, 0, .5)))
    ct <- rnorm(1); hs <- ((hrs %% 24) - 11.5) / 6.9
    z <- exp(rnorm(1, 0, 0.8))
    eta <- -3.5 + 0.4 * hl - 0.1 * hl^2 + 0.3 * ct + 0.4 * hs
    data.frame(id = paste0("unit", i), start = hrs, stop = hrs + 1,
               status = rbinom(fu, 1, 1 - exp(-z * exp(eta))),
               heatload = hl, calib_tb = ct + rnorm(fu, 0, .2), hours_sc = hs)
  })
  d <- do.call(rbind, rows)
  f <- rstpm2::stpm2(Surv(start, stop, status) ~ heatload + I(heatload^2) + calib_tb + heatload:calib_tb +
                       hours_sc + I(hours_sc^2), data = d, df = 3,
                     cluster = "id", RandDist = "LogN", recurrent = TRUE)
  list(fit = f, data = d)
}

test_that("every function runs on an hourly recurrent LogN fit", {
  skip_on_cran()
  h <- hourly_fit()
  res <- simulate_residuals(h$fit, nsim = 0, seed = 1, progress = FALSE)
  expect_true(res$recurrent)
  expect_true(res$interval)
  expect_equal(nrow(res$r), nrow(h$data))
  pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(res))
  expect_silent(plot(res, covariate = "heatload"))
  dx <- diagnose(res)
  expect_s3_class(dx, "sd_diagnosis")
  expect_output(print(dx))
  expect_silent(plot(dx))
  for (o in list(test_uniformity(res), test_distribution(res), test_outliers(res),
                 calibrate_cumhaz(res), check_frailty(res), test_cluster(res),
                 check_event_dependence(res), test_temporal(res, time = "start"))) {
    expect_true(is.finite(o$p.value) || is.na(o$p.value))
    expect_no_error(plot(o))
  }
  expect_error(calibrate_survival(res), "recurrent")
  ph <- test_ph(res)
  expect_true(all(is.finite(ph$table$p.value)))
  ff <- check_functional_form(res)
  expect_true(isTRUE(ff$frailty))
  expect_true(all(ff$table$p.value >= 0 & ff$table$p.value <= 1))
  expect_no_error(plot(ph)); expect_no_error(plot(ff))
})
