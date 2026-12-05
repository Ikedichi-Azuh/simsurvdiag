#' Diagnostic plots for a survres object
#'
#' The default page depends on the model:
#'
#' * With categorical covariates: overall Kaplan-Meier with the model curve,
#'   Kaplan-Meier by each group, and the Cox-Snell plot
#'   (`which = c("km", "km_groups", "coxsnell")`).
#' * Without them: overall Kaplan-Meier with the model curve, the Cox-Snell
#'   plot, a histogram of Cox-Snell residuals, and residuals against fitted
#'   values (`which = c("km", "coxsnell", "cs_hist", "residuals")`).
#'
#' Available panels:
#'
#' * `"km"`: overall Kaplan-Meier estimate (no covariates) with its shaded
#'   95% band and the model's expected survival with its own band
#'   ([plot_km()]).
#' * `"km_groups"`: Kaplan-Meier curve with shaded 95% band for each group,
#'   one panel per variable in `by` (default: every categorical covariate in
#'   the model). Time-varying groups use Simon-Makuch risk sets.
#' * `"coxsnell"`: Cox-Snell residuals \eqn{r_i = \hat H(t_i | x_i) -
#'   \hat H(t_{0i} | x_i)} (summed over a subject's rows when `id` is given;
#'   marginal over the frailty for frailty fits). Under a correct model they
#'   behave as a censored Exp(1) sample, so their Nelson-Aalen cumulative
#'   hazard, plotted against r with censoring indicators carried over, should
#'   follow the line of identity.
#' * `"cs_hist"`: histogram of Cox-Snell residuals with the Exp(1) density.
#'   A censored residual understates the subject's full residual, so each one
#'   has an independent Exp(1) draw added; by the memoryless property the
#'   result is exactly Exp(1) under the model. The censored share of each bar
#'   is shaded lighter.
#' * `"residuals"`: residuals against fitted values. Residuals are the
#'   normal-scale randomized residuals (N(0, 1) under the model, censoring
#'   included); the fitted value is the log cumulative hazard at the median
#'   event time. Smoothed 0.25, 0.5 and 0.75 quantile curves should follow the
#'   dashed lines at their N(0, 1) targets. Raw Cox-Snell or martingale
#'   residuals against fitted values are skewed and pulled down by censoring,
#'   so they show patterns even for a correct model.
#' * `"qq"`, `"hist"`: uniform QQ plot with 95% envelope and histogram of the
#'   randomized residuals.
#'
#' @param x A `survres` object.
#' @param which Panels to draw, by name. `NULL` picks the default page above.
#' @param by Grouping variables for `"km_groups"`.
#' @param covariate Optional numeric vector, or the name of a column of the
#'   fitting data, to use instead of the fitted value in `"residuals"`.
#' @param ask Pause between pages when drawing on screen.
#' @param ... Passed to the panel plotting calls.
#' @export
plot.survres <- function(x, which = NULL, by = NULL, covariate = NULL, ask = FALSE, ...) {
  all_plots <- c("km", "km_groups", "coxsnell", "cs_hist", "residuals", "qq", "hist")
  if (is.null(by)) by <- default_groups(x)
  if (is.null(which)) {
    which <- if (length(by)) c("km", "km_groups", "coxsnell") else c("km", "coxsnell", "cs_hist", "residuals")
  }
  if (is.numeric(which)) which <- all_plots[which]
  which <- match.arg(which, all_plots, several.ok = TRUE)
  if (!length(by)) which <- setdiff(which, "km_groups")
  panels <- unlist(lapply(which, function(w) if (w == "km_groups") paste0("km_groups:", by) else w))
  if (length(panels) > 1) {
    op <- graphics::par(mfrow = c(min(2, ceiling(length(panels) / 2)), 2), mar = c(4, 4, 2.5, 1),
                        ask = ask && grDevices::dev.interactive())
    on.exit(graphics::par(op))
  }
  for (p in panels) {
    if (startsWith(p, "km_groups:")) {
      plot_km(x, by = sub("km_groups:", "", p, fixed = TRUE), ...)
    } else switch(p,
      km = plot_km(x, ...),
      coxsnell = plot_coxsnell(x, ...),
      cs_hist = plot_cs_hist(x, ...),
      residuals = plot_resid_vs(x, covariate = covariate, ...),
      qq = plot_qq_uniform(x, ...),
      hist = plot_hist_uniform(x, ...))
  }
  invisible(x)
}

plot_cs_hist <- function(x, ...) {
  d <- x$response$status
  ## censored residual + Exp(1) is Exp(1) under the model (memorylessness);
  ## equivalently -log(1 - u) for the randomized residual u.
  r <- -log(1 - x$u[, 1])
  n <- length(r)
  br <- pretty(c(0, r), n = grDevices::nclass.FD(r))
  w <- diff(br)
  ce <- graphics::hist(r[d == 1], breaks = br, plot = FALSE)$counts
  cc <- graphics::hist(r[d == 0], breaks = br, plot = FALSE)$counts
  dens_e <- ce / (n * w)
  dens_c <- cc / (n * w)
  top <- max(dens_e + dens_c, 1)
  graphics::plot(NA, xlim = range(br), ylim = c(0, top * 1.05), xlab = "Cox-Snell residual",
                 ylab = "Density", main = "Cox-Snell residual histogram", ...)
  graphics::rect(br[-length(br)], 0, br[-1], dens_e, col = "grey55", border = "white")
  graphics::rect(br[-length(br)], dens_e, br[-1], dens_e + dens_c, col = "grey85", border = "white")
  xs <- seq(0, max(br), length.out = 200)
  graphics::lines(xs, stats::dexp(xs), col = "#1f6fb4", lwd = 2)
  compact_legend(c("Events", "Censored (+ Exp(1) draw)", "Exp(1) density"),
                 fill = c("grey55", "grey85", NA), col = c(NA, NA, "#1f6fb4"),
                 lwd = c(NA, NA, 2), lty = c(NA, NA, 1))
}

plot_qq_uniform <- function(x, ...) {
  u <- sort(x$u[, 1])
  n <- length(u)
  i <- seq_len(n)
  e <- (i - 0.5) / n
  lo <- stats::qbeta(0.025, i, n - i + 1)
  hi <- stats::qbeta(0.975, i, n - i + 1)
  p <- test_uniformity(x)$p.value
  graphics::plot(e, u, type = "n", xlab = "Expected uniform quantile", ylab = "Residual u",
                 main = sprintf("Uniform QQ (p = %s)", format.pval(p, digits = 2)), ...)
  graphics::polygon(c(e, rev(e)), c(lo, rev(hi)), col = grDevices::adjustcolor("grey70", 0.5), border = NA)
  graphics::abline(0, 1, col = "grey40")
  out <- u < lo | u > hi
  graphics::points(e, u, pch = 16, cex = 0.5, col = ifelse(out, "firebrick", "black"))
}

plot_hist_uniform <- function(x, bins = 10, ...) {
  u <- x$u[, 1]
  n <- length(u)
  h <- graphics::hist(u, breaks = seq(0, 1, length.out = bins + 1), plot = FALSE)
  lo <- stats::qbinom(0.025, n, 1 / bins)
  hi <- stats::qbinom(0.975, n, 1 / bins)
  graphics::plot(h, main = "Residual histogram", xlab = "Residual u", col = "grey85", border = "white",
                 ylim = c(0, max(h$counts, hi) * 1.05), ...)
  graphics::rect(0, lo, 1, hi, col = grDevices::adjustcolor("steelblue", 0.15), border = NA)
  graphics::abline(h = n / bins, col = "steelblue", lty = 2)
}

plot_resid_vs <- function(x, covariate = NULL, ...) {
  r <- x$r[, 1]
  if (is.null(covariate)) {
    z <- x$risk; lab <- "Fitted value: log H(median event time | x)"
  } else if (is.character(covariate)) {
    z <- x$data[[covariate]][x$first_row]; lab <- covariate
  } else {
    z <- covariate; lab <- deparse(substitute(covariate))
  }
  graphics::plot(z, r, pch = 16, cex = 0.6, col = "grey45", xlab = lab, ylab = "Residual r (normal scale)",
                 main = if (is.null(covariate)) "Residuals vs fitted values" else "Residuals vs covariate", ...)
  taus <- c(0.25, 0.5, 0.75)
  graphics::abline(h = stats::qnorm(taus), lty = 2, col = "grey30")
  ql <- quantile_lines(z, r, taus)
  for (k in seq_along(taus)) graphics::lines(ql$x, ql$q[, k], col = "firebrick", lwd = 2)
}

quantile_lines <- function(z, r, taus) {
  ok <- is.finite(z) & is.finite(r)
  z <- z[ok]; r <- r[ok]
  xs <- seq(min(z), max(z), length.out = 100)
  if (requireNamespace("quantreg", quietly = TRUE) && length(unique(z)) > 5) {
    bz <- splines::bs(z, df = 4)
    nb <- stats::predict(bz, xs)
    q <- vapply(taus, function(tau) {
      f <- quantreg::rq(r ~ bz, tau = tau)
      as.numeric(cbind(1, nb) %*% stats::coef(f))
    }, numeric(length(xs)))
  } else {
    ## without quantreg: quantiles in overlapping windows of sorted z, smoothed
    o <- order(z); z <- z[o]; r <- r[o]
    k <- max(15, floor(length(z) / 6))
    cen <- unique(round(seq(k / 2, length(z) - k / 2, length.out = 25)))
    xs <- vapply(cen, function(c0) stats::median(z[max(1, c0 - k %/% 2):min(length(z), c0 + k %/% 2)]), numeric(1))
    q <- vapply(taus, function(tau) {
      qq <- vapply(cen, function(c0) stats::quantile(r[max(1, c0 - k %/% 2):min(length(z), c0 + k %/% 2)], tau),
                   numeric(1))
      stats::lowess(xs, qq, f = 0.5)$y
    }, numeric(length(xs)))
  }
  list(x = xs, q = matrix(q, ncol = length(taus)))
}

plot_coxsnell <- function(x, ...) {
  cs <- x$coxsnell
  d <- x$response$status
  km <- survival::survfit(survival::Surv(cs, d) ~ 1)
  H <- cumsum(km$n.event / km$n.risk)   # Nelson-Aalen estimate
  lim <- c(0, max(c(km$time, H)))
  graphics::plot(c(0, km$time), c(0, H), type = "s", xlim = lim, ylim = lim, xlab = "Cox-Snell residual",
                 ylab = "Nelson-Aalen cumulative hazard", main = "Cox-Snell plot", ...)
  graphics::abline(0, 1, col = "grey40", lty = 2)
}
