#' Residual plots for a survres object
#'
#' 1. Uniform QQ plot of the randomized residuals with a 95% pointwise
#'    envelope (order statistics of U(0, 1) are Beta(i, n - i + 1)).
#' 2. Histogram of residuals with the expected count and a 95% binomial band.
#' 3. Normal-scale residuals against the risk score, with the 0.25, 0.5 and
#'    0.75 quantile lines (quantreg if installed, otherwise binned quantiles)
#'    and their targets as dashed lines.
#' 4. Cox-Snell plot: Nelson-Aalen cumulative hazard of the Cox-Snell
#'    residuals against the line of identity.
#'
#' @param x A `survres` object.
#' @param which Panels to draw.
#' @param covariate Optional numeric vector, or the name of a column of the
#'   fitting data, to use instead of the risk score on panel 3.
#' @param ... Passed to the panel plotting calls.
#' @export
plot.survres <- function(x, which = 1:4, covariate = NULL, ...) {
  if (length(which) > 1) {
    op <- graphics::par(mfrow = c(ceiling(length(which) / 2), 2), mar = c(4, 4, 2.5, 1))
    on.exit(graphics::par(op))
  }
  for (w in which) switch(as.character(w),
    "1" = plot_qq_uniform(x, ...),
    "2" = plot_hist_uniform(x, ...),
    "3" = plot_resid_vs(x, covariate = covariate, ...),
    "4" = plot_coxsnell(x, ...))
  invisible(x)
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
    z <- x$risk; lab <- "Risk score: log H(median event time | x)"
  } else if (is.character(covariate)) {
    z <- x$data[[covariate]]; lab <- covariate
  } else {
    z <- covariate; lab <- deparse(substitute(covariate))
  }
  graphics::plot(z, r, pch = 16, cex = 0.4, col = "grey45", xlab = lab, ylab = "Residual r (normal scale)",
                 main = "Residuals vs predictor", ...)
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
    br <- unique(stats::quantile(z, seq(0, 1, length.out = 11)))
    g <- cut(z, br, include.lowest = TRUE)
    mids <- tapply(z, g, stats::median)
    q <- vapply(taus, function(tau) as.numeric(tapply(r, g, stats::quantile, probs = tau)), numeric(length(mids)))
    xs <- as.numeric(mids)
  }
  list(x = xs, q = matrix(q, ncol = length(taus)))
}

plot_coxsnell <- function(x, ...) {
  cs <- x$coxsnell
  d <- x$response$status
  na <- survival::survfit(survival::Surv(cs, d) ~ 1)
  H <- -log(na$surv)
  lim <- c(0, max(c(na$time, H[is.finite(H)])))
  graphics::plot(na$time, H, type = "s", xlim = lim, ylim = lim, xlab = "Cox-Snell residual",
                 ylab = "Cumulative hazard of residuals", main = "Cox-Snell plot", ...)
  graphics::abline(0, 1, col = "grey40", lty = 2)
}
