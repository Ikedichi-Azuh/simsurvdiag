## Diagnostics 4, 5 and 16: survival calibration, cumulative hazard
## calibration, concordance.

## Subject-level predicted failure probability at t from each subject's first
## (baseline) row. Warns when covariates change within subjects.
predict_F_at <- function(res, t) {
  dat <- res$data[res$first_row, , drop = FALSE]
  if (length(unique(res$id)) < length(res$id))
    warning("Subjects have several rows; predictions at the horizon use each subject's ",
            "baseline covariates, so time-varying covariates are held at their first value.",
            call. = FALSE)
  1 - sd_predict(res$fit, dat, times = rep(t, nrow(dat)), type = "surv", marginal = TRUE)
}

default_horizons <- function(res) {
  ev <- res$response$time[res$response$status == 1]
  as.numeric(stats::quantile(ev, c(0.25, 0.5, 0.75), names = FALSE))
}

#' Survival probability calibration (diagnostic 4)
#'
#' At each horizon \eqn{t^*}, compares predicted failure probability
#' \eqn{\hat F(t^*) = 1 - \hat S(t^* | x)} with the observed probability,
#' estimated by a Cox model of the outcome on a natural spline of
#' \eqn{\log(-\log \hat S(t^* | x))} (Austin, Harrell and van Klaveren 2020).
#' Reports the integrated calibration index (ICI, mean absolute difference),
#' E50 and E90 (median and 90th percentile of the absolute difference), and a
#' grouped test: subjects are split into `groups` by predicted risk, the
#' Kaplan-Meier failure probability of each group is compared with its mean
#' prediction, and the standardized squared differences are summed
#' (chi-square with `groups` degrees of freedom; D'Agostino-Nam type).
#'
#' @inheritParams test_uniformity
#' @param times Horizons; default the quartiles of observed event times.
#' @param groups Number of risk groups for the grouped test.
#' @param df Spline degrees of freedom for the smooth calibration curve.
#' @return An `sd_test` object; `$extra` holds the curves and grouped data
#'   for plotting with `plot()`.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' cs <- calibrate_survival(res)
#' cs
#' plot(cs)
#' @export
calibrate_survival <- function(res, times = NULL, groups = 10, df = 3) {
  stopifnot(inherits(res, "survres"))
  no_recurrent(res, "calibrate_survival()")
  if (is.null(times)) times <- default_horizons(res)
  resp <- res$response
  rows <- list(); curves <- list(); grouped <- list()
  for (t in times) {
    Fp <- pmin(pmax(predict_F_at(res, t), 1e-8), 1 - 1e-8)
    cll <- log(-log(1 - Fp))
    ## smooth calibration curve
    cd <- data.frame(time = resp$time, status = resp$status, cll = cll)
    cfit <- survival::coxph(survival::Surv(time, status) ~ splines::ns(cll, df = df), data = cd)
    nd <- data.frame(time = t, status = 1, cll = cll)
    Fo <- 1 - exp(-stats::predict(cfit, newdata = nd, type = "expected"))
    ad <- abs(Fo - Fp)
    ## grouped Kaplan-Meier
    g <- cut(Fp, unique(stats::quantile(Fp, seq(0, 1, length.out = groups + 1))), include.lowest = TRUE)
    gk <- do.call(rbind, lapply(levels(g), function(lv) {
      i <- g == lv
      km <- survival::survfit(survival::Surv(resp$time[i], resp$status[i]) ~ 1)
      s <- summary(km, times = t, extend = TRUE)
      data.frame(group = lv, n = sum(i), predicted = mean(Fp[i]), observed = 1 - s$surv,
                 se = s$std.err)
    }))
    ## Variance under the model: binomial at the predicted probability,
    ## inflated for censoring by the ratio of the Greenwood variance to the
    ## binomial variance at the observed probability. The Kaplan-Meier
    ## standard error alone is unstable in groups with few events.
    vb_obs <- gk$observed * (1 - gk$observed) / gk$n
    infl <- ifelse(is.finite(gk$se) & vb_obs > 0, pmax(1, gk$se^2 / vb_obs), 1)
    v <- gk$predicted * (1 - gk$predicted) / gk$n * infl
    ok <- is.finite(v) & v > 0
    chi <- sum(((gk$observed - gk$predicted)^2 / v)[ok])
    p <- stats::pchisq(chi, sum(ok), lower.tail = FALSE)
    rows[[length(rows) + 1]] <- data.frame(time = t, ICI = mean(ad), E50 = stats::median(ad),
                                           E90 = unname(stats::quantile(ad, 0.9)),
                                           chisq = chi, df = sum(ok), p.value = p)
    o <- order(Fp)
    curves[[length(curves) + 1]] <- data.frame(time = t, predicted = Fp[o], observed = Fo[o])
    grouped[[length(grouped) + 1]] <- cbind(time = t, gk)
  }
  tab <- do.call(rbind, rows)
  out <- new_sd_test("Survival probability calibration (diagnostic 4)", tab,
                     cauchy_combine(tab$p.value),
                     details = list(note = "ICI, E50, E90: absolute predicted - observed failure probability."),
                     extra = list(curves = do.call(rbind, curves), grouped = do.call(rbind, grouped)))
  class(out) <- c("sd_calibration", class(out))
  out
}

#' @export
plot.sd_calibration <- function(x, ...) {
  tt <- unique(x$table$time)
  ## square panels: predicted and observed share the same scale
  op <- graphics::par(mfrow = c(1, length(tt)), mar = c(4, 4, 2.5, 1), pty = "s")
  on.exit(graphics::par(op))
  for (t in tt) {
    cv <- x$extra$curves[x$extra$curves$time == t, ]
    gk <- x$extra$grouped[x$extra$grouped$time == t, ]
    lim <- c(0, max(c(cv$predicted, cv$observed, gk$observed + 1.96 * gk$se), na.rm = TRUE))
    r <- x$table[x$table$time == t, ]
    graphics::plot(cv$predicted, cv$observed, type = "l", lwd = 2, col = "#1f6fb4", xlim = lim, ylim = lim,
                   xlab = "Predicted failure probability", ylab = "Observed failure probability",
                   main = sprintf("t = %s  (ICI = %.3f)", format(signif(t, 3)), r$ICI), ...)
    graphics::abline(0, 1, lty = 2, col = "grey40")
    graphics::segments(gk$predicted, pmax(gk$observed - 1.96 * gk$se, 0),
                       gk$predicted, gk$observed + 1.96 * gk$se, col = "grey50")
    graphics::points(gk$predicted, gk$observed, pch = 16, cex = 0.8)
    graphics::rug(cv$predicted, col = "grey60")
  }
  invisible(x)
}

#' Cumulative hazard calibration (diagnostic 5)
#'
#' Compares observed events with expected events, the sum of the model's
#' cumulative hazard over follow-up, in cells defined by risk group and by
#' time band. Expected events for a row in band \[a, b) are
#' \eqn{H(\min(t, b) | x) - H(\max(t_0, a) | x)} when follow-up overlaps the
#' band. Each cell gets an O/E ratio with an exact Poisson test; the global
#' statistic sums \eqn{(O - E)^2 / E} over cells.
#'
#' @inheritParams test_uniformity
#' @param groups Number of risk groups (by the fitted risk score).
#' @param bands Number of time bands (quantiles of event times) or a vector
#'   of cut points.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' ch <- calibrate_cumhaz(res)
#' ch
#' plot(ch)
#' @export
calibrate_cumhaz <- function(res, groups = 5, bands = 4) {
  stopifnot(inherits(res, "survres"))
  resp <- res$row_response
  dat <- res$data
  sub_of_row <- match(res$id, unique(res$id))
  risk <- res$risk[sub_of_row]
  ## risk groups hold equal shares of the expected events (not of the rows),
  ## so no cell has a tiny expected count; with many low-risk rows (hourly
  ## data) equal-row groups give cells with expected < 1, where the Poisson
  ## chi-square is far too large
  Hfull <- pmax(sd_predict(res$fit, dat, times = resp$time, type = "cumhaz") -
                  ifelse(resp$t0 > 0, sd_predict(res$fit, dat, times = resp$t0, type = "cumhaz"), 0), 0)
  o <- order(risk)
  ce <- cumsum(Hfull[o]) / sum(Hfull)
  rg <- integer(length(risk))
  rg[o] <- pmin(groups, floor(ce * groups * (1 - 1e-9)) + 1L)
  rg <- match(rg, sort(unique(rg)))
  cuts <- if (length(bands) == 1) {
    c(0, stats::quantile(resp$time[resp$status == 1], seq(0, 1, length.out = bands + 1))[-c(1, bands + 1)], Inf)
  } else sort(unique(c(0, bands, Inf)))
  cuts <- unique(as.numeric(cuts))
  nb <- length(cuts) - 1
  ## For frailty fits, expected events conditional on each cluster's empirical
  ## Bayes frailty: events in a cluster are not independent given only the
  ## marginal hazard, which would make the Poisson chi-square too narrow.
  fp <- frailty_par(res$fit)
  zrow <- if (is.null(fp)) 1 else {
    z <- subject_OE(res)$z
    unname(z[as.character(fp$cluster)])
  }
  Hc <- function(times) zrow * sd_predict(res$fit, dat, times = times, type = "cumhaz")
  Ht0 <- Hc(resp$t0)
  cells <- list()
  for (b in seq_len(nb)) {
    a <- cuts[b]; e <- cuts[b + 1]
    lo <- pmax(resp$t0, a); hi <- pmin(resp$time, e)
    ov <- hi > lo
    Hlo <- ifelse(lo > resp$t0, Hc(lo), Ht0)
    Hhi <- Hc(ifelse(is.finite(hi), hi, resp$time))
    E <- ifelse(ov, Hhi - Hlo, 0)
    O <- resp$status == 1 & resp$time > a & resp$time <= e
    for (k in sort(unique(rg))) {
      i <- rg == k
      cells[[length(cells) + 1]] <- data.frame(
        risk_group = k, band = sprintf("(%s, %s]", format(signif(a, 3)), format(signif(e, 3))),
        observed = sum(O[i]), expected = sum(E[i]))
    }
  }
  tab <- do.call(rbind, cells)
  tab$ratio <- tab$observed / tab$expected
  tab$p.value <- vapply(seq_len(nrow(tab)), function(k)
    if (tab$expected[k] > 0) stats::poisson.test(tab$observed[k], tab$expected[k])$p.value else NA_real_,
    numeric(1))
  ok <- tab$expected > 0
  chi <- sum(((tab$observed - tab$expected)^2 / tab$expected)[ok])
  ## the model's own score equations fix the event totals by time band
  ## (baseline) and by risk group (covariates), as for the interaction in a
  ## two-way table; a model with fewer parameters than that removes fewer
  nrg <- length(unique(rg))
  dfree <- max(1, sum(ok) - min(length(sd_coef(res$fit)), nb + nrg - 1))
  p <- stats::pchisq(chi, dfree, lower.tail = FALSE)
  out <- new_sd_test("Cumulative hazard calibration (diagnostic 5)", tab, p,
                     details = list(note = sprintf("Global chi-square %.2f on %d df.", chi, dfree)),
                     extra = list(chisq = chi, df = dfree, risk_group_row = rg))
  out$res <- res
  class(out) <- c("sd_cumhaz", class(out))
  out
}

#' @export
plot.sd_cumhaz <- function(x, ...) {
  res <- x$res
  resp <- res$row_response
  rg <- x$extra$risk_group_row
  Hs <- sd_predict(res$fit, res$data, times = resp$t0, type = "cumhaz")
  grid <- stats::quantile(c(0, resp$time), seq(0, 1, length.out = 60), names = FALSE)
  He <- vapply(grid, function(t) {
    hi <- pmin(resp$time, t)
    ifelse(hi > resp$t0, sd_predict(res$fit, res$data, times = pmax(hi, resp$t0), type = "cumhaz") - Hs, 0)
  }, numeric(nrow(resp)))
  levs <- sort(unique(rg))
  cols <- grDevices::hcl.colors(max(3, length(levs)), "Dark 3")[seq_along(levs)]
  E <- vapply(levs, function(k) colSums(He[rg == k, , drop = FALSE]), numeric(length(grid)))
  O <- vapply(levs, function(k) vapply(grid, function(t) sum(resp$status[rg == k] == 1 & resp$time[rg == k] <= t),
                                        numeric(1)), numeric(length(grid)))
  graphics::plot(NA, xlim = range(grid), ylim = c(0, max(O, E)), xlab = "Time", ylab = "Cumulative events",
                 main = sprintf("Observed vs expected by risk group (p = %s)", format.pval(x$p.value, digits = 2)), ...)
  for (k in seq_along(levs)) {
    graphics::polygon(c(grid, rev(grid)), c(pmax(E[, k] - 1.96 * sqrt(E[, k]), 0), rev(E[, k] + 1.96 * sqrt(E[, k]))),
                      col = grDevices::adjustcolor(cols[k], 0.15), border = NA)
    graphics::lines(grid, E[, k], col = cols[k], lwd = 2, lty = 2)
    graphics::lines(grid, O[, k], col = cols[k], lwd = 2, type = "s")
  }
  graphics::legend("topleft", legend = c(paste("Risk group", levs, if (length(levs) > 0) c("(lowest)", rep("", length(levs) - 2), "(highest)")[seq_along(levs)] else ""), "solid: observed, dashed: expected (95% Poisson band)"),
                   col = c(cols, NA), lwd = c(rep(2, length(levs)), NA), bty = "n", cex = 0.75, y.intersp = 0.85,
                   seg.len = 1.5)
  invisible(x)
}

#' Concordance (diagnostic 16)
#'
#' Harrell's C between the model's risk ranking and observed survival, and
#' Uno's inverse-probability-of-censoring weighted C truncated at `tau`. The
#' risk ranking is the predicted failure probability at `horizon`, which
#' equals ranking by the linear predictor for proportional hazards fits and
#' stays well defined when hazard ratios change over time.
#'
#' @inheritParams test_uniformity
#' @param horizon Time at which risk is ranked; default the median event time.
#' @param tau Truncation time for Uno's C; default the 90th percentile of
#'   observed times.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' concordance_index(res)
#' @export
concordance_index <- function(res, horizon = NULL, tau = NULL) {
  stopifnot(inherits(res, "survres"))
  no_recurrent(res, "concordance_index()")
  resp <- res$response
  if (is.null(horizon)) horizon <- stats::median(resp$time[resp$status == 1])
  if (is.null(tau)) tau <- unname(stats::quantile(resp$time, 0.9))
  Fp <- predict_F_at(res, horizon)
  y <- survival::Surv(resp$time, resp$status)
  h <- survival::concordance(y ~ Fp, reverse = TRUE)
  u <- survival::concordance(y ~ Fp, reverse = TRUE, timewt = "n/G2", ymax = tau)
  tab <- data.frame(index = c("Harrell's C", sprintf("Uno's C (tau = %s)", format(signif(tau, 3)))),
                    estimate = c(h$concordance, u$concordance),
                    se = sqrt(c(h$var, u$var)))
  z <- stats::qnorm(0.975)
  tab$lower <- tab$estimate - z * tab$se
  tab$upper <- tab$estimate + z * tab$se
  new_sd_test("Concordance (diagnostic 16)", tab, NULL,
              details = list(note = sprintf("Risk ranked by predicted failure probability at t = %s.",
                                            format(signif(horizon, 3)))))
}

no_recurrent <- function(res, what) {
  if (isTRUE(res$recurrent))
    stop(what, " needs one event per subject and does not apply to recurrent events.", call. = FALSE)
}
