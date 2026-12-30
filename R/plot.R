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
#'   follow the line of identity. The shaded band is a pointwise confidence
#'   band (Aalen variance, log scale); the line leaving the band indicates
#'   lack of fit.
#' * `"cs_hist"`: histogram of Cox-Snell residuals with the Exp(1) density.
#'   A censored residual understates the subject's full residual, so each one
#'   has an independent Exp(1) draw added; by the memoryless property the
#'   result is exactly Exp(1) under the model. The censored share of each bar
#'   is shaded lighter.
#' * `"residuals"`: martingale residuals (observed minus expected number of
#'   events; marginal over the frailty for frailty fits) against the linear
#'   predictor, or against `covariate`, as in Therneau, Grambsch and Fleming
#'   (1990). The blue line is a natural spline smooth (4 df) with a 95%
#'   simultaneous band from a bootstrap over subjects. Under a correct model it stays
#'   near the dashed zero line; it turns red where the band excludes 0. A
#'   bend against a covariate suggests the wrong functional form.
#' * `"quantiles"`: DHARMa-style residuals against fitted values. Residuals are the
#'   normal-scale randomized residuals (N(0, 1) under the model, censoring
#'   included); the fitted value is the log cumulative hazard at the median
#'   event time. Smoothed 0.25, 0.5 and 0.75 quantile curves should follow the
#'   dashed lines at their N(0, 1) targets, staying inside their shaded 95%
#'   simultaneous bands, obtained by applying the same smoother to standard
#'   normal draws at the observed fitted values. Stretches of a curve outside
#'   its band are drawn in red. These are on the normal
#'   scale, so their spread is symmetric and easier to read than martingale
#'   residuals.
#' * `"mcf"` (recurrent events, replaces `"km"`): the observed mean
#'   cumulative number of events per subject (Nelson-Aalen) against the
#'   model's expected curve. The shaded band is a pointwise 95% band for the
#'   observed curve from the Lawless-Nadeau robust variance, which treats
#'   subjects as independent and so includes frailty variation; a model
#'   curve outside it indicates lack of fit over time. For recurrent events each row (gap between
#'   events) has its own residual, conditional on the subject's history.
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
  all_plots <- c("km", "km_groups", "coxsnell", "cs_hist", "residuals", "quantiles", "mcf")
  rec <- isTRUE(x$recurrent)
  if (rec) by <- character(0) else if (is.null(by)) by <- default_groups(x)
  if (is.null(which)) {
    which <- if (rec) c("mcf", "coxsnell", "cs_hist", "residuals")
             else if (length(by)) c("km", "km_groups", "coxsnell") else c("km", "coxsnell", "cs_hist", "residuals")
  }
  if (is.numeric(which)) which <- all_plots[which]
  which <- match.arg(which, all_plots, several.ok = TRUE)
  if (!length(by)) which <- setdiff(which, "km_groups")
  if (rec) which <- unique(sub("^km$", "mcf", which))
  if (!rec) which <- setdiff(which, "mcf")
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
      mcf = plot_mcf(x, ...),
      coxsnell = plot_coxsnell(x, ...),
      cs_hist = plot_cs_hist(x, ...),
      residuals = plot_martingale(x, covariate = covariate, ...),
      quantiles = plot_resid_vs(x, covariate = covariate, ...))
  }
  invisible(x)
}

plot_cs_hist <- function(x, ...) {
  d <- x$response$status
  ## censored residual + Exp(1) is Exp(1) under the model (memorylessness);
  ## equivalently -log(1 - u) for the randomized residual u.
  r <- -log(1 - x$u[, 1])
  n <- length(r)
  ## at most 30 bars, over the range holding 99.9% of residuals
  top_r <- stats::quantile(r, 0.999)
  r <- pmin(r, top_r)
  br <- pretty(c(0, top_r), n = min(30, max(10, grDevices::nclass.FD(r))))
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

plot_resid_vs <- function(x, covariate = NULL, nband = 99, level = 0.95, xlab = NULL, ...) {
  r <- x$r[, 1]
  if (is.null(covariate)) {
    z <- x$risk; lab <- "Fitted value: log H(median event time | x)"
  } else if (is.character(covariate)) {
    z <- x$data[[covariate]][x$first_row]; lab <- covariate
  } else {
    z <- covariate; lab <- deparse(substitute(covariate))
  }
  if (!is.null(xlab)) lab <- xlab
  big <- length(r) > 2000
  graphics::plot(z, r, pch = 16, cex = if (big) 0.35 else 0.6,
                 col = if (big) grDevices::adjustcolor("grey30", min(0.5, 2000 / length(r) + 0.05)) else "grey45", xlab = lab, ylab = "Residual r (normal scale)",
                 main = if (is.null(covariate)) "Residuals vs fitted values" else "Residuals vs covariate", ...)
  taus <- c(0.25, 0.5, 0.75)
  ql <- quantile_lines(z, r, taus)
  ## Band for each smoothed quantile curve under the model: the residuals are
  ## N(0, 1) and independent of the fitted value, so the same smoother is
  ## applied to standard normal draws at the observed fitted values.
  bands <- NULL
  if (nband > 0) {
    ## with many points the null curves are computed on a subsample of the
    ## fitted values and their spread rescaled to the full sample size
    zf <- z[is.finite(z) & is.finite(r)]
    m <- min(length(zf), 5000)
    sims <- with_seed(x$rseed, {
      zs <- if (m < length(zf)) zf[sample.int(length(zf), m)] else zf
      lapply(seq_len(nband), function(b) quantile_lines(zs, stats::rnorm(m), taus, xs = ql$x)$q)
    })
    shrink <- sqrt(m / length(zf))
    a <- (1 - level) / 2
    ## simultaneous bands: mean +/- c * sd, with c the `level` quantile of
    ## each simulated curve's largest standardized deviation, so a curve
    ## under the model stays entirely inside with probability `level`
    bands <- lapply(seq_along(taus), function(k) {
      qk <- vapply(sims, function(m) m[, k], numeric(length(ql$x)))
      mu <- rowMeans(qk); sdv <- pmax(apply(qk, 1, stats::sd), 1e-8)
      cmax <- stats::quantile(apply(abs(qk - mu) / sdv, 2, max), level)
      mu <- stats::qnorm(taus[k]) + (mu - stats::qnorm(taus[k])) * shrink
      list(lo = mu - cmax * sdv * shrink, hi = mu + cmax * sdv * shrink)
    })
    for (b in bands)
      graphics::polygon(c(ql$x, rev(ql$x)), c(b$lo, rev(b$hi)), col = grDevices::adjustcolor("#1f6fb4", 0.2),
                        border = NA)
  }
  graphics::abline(h = stats::qnorm(taus), lty = 2, col = "grey30")
  ## curves are blue; the stretches outside their band are red
  any_out <- FALSE
  for (k in seq_along(taus)) {
    y <- ql$q[, k]
    graphics::lines(ql$x, y, col = "#1f6fb4", lwd = 2)
    if (!is.null(bands)) {
      out <- y < bands[[k]]$lo | y > bands[[k]]$hi
      any_out <- any_out || any(out)
      yo <- ifelse(out, y, NA)
      ## extend each red stretch to its neighbours so short runs are visible
      yo[c(FALSE, out[-length(out)]) | c(out[-1], FALSE)] <- y[c(FALSE, out[-length(out)]) | c(out[-1], FALSE)]
      graphics::lines(ql$x, yo, col = "firebrick", lwd = 2.5)
    }
  }
  if (nband > 0)
    graphics::legend("topright", bty = "o", bg = grDevices::adjustcolor("white", 0.85), box.col = NA, cex = 0.7, lty = c(1, 1, NA), lwd = c(2, 2.5, NA), pch = c(NA, NA, 15),
                     pt.cex = 1.6, col = c("#1f6fb4", "firebrick", grDevices::adjustcolor("#1f6fb4", 0.2)),
                     legend = c("Quartile curves", "Outside band", sprintf("%.0f%% simultaneous band (model)", 100 * level)))
  invisible(list(any_outside = any_out))
}

quantile_lines <- function(z, r, taus, xs = NULL) {
  ok <- is.finite(z) & is.finite(r)
  z <- z[ok]; r <- r[ok]
  if (is.null(xs)) xs <- seq(min(z), max(z), length.out = 100)
  meth <- if (length(r) > 5000) "fn" else "br"
  if (requireNamespace("quantreg", quietly = TRUE) && length(unique(z)) > 5) {
    ## natural spline with 3 df: linear beyond the boundary knots, so the
    ## curves stay close to straight lines when the model fits
    bz <- suppressWarnings(splines::ns(z, df = 3, Boundary.knots = range(xs)))
    nb <- stats::predict(bz, xs)
    q <- vapply(taus, function(tau) {
      f <- suppressWarnings(quantreg::rq(r ~ bz, tau = tau, method = meth))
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

plot_coxsnell <- function(x, level = 0.95, ...) {
  cs <- x$coxsnell
  d <- x$response$status
  km <- survival::survfit(survival::Surv(cs, d) ~ 1)
  H <- cumsum(km$n.event / km$n.risk)   # Nelson-Aalen estimate
  ## Aalen variance and a log-transformed pointwise confidence band
  se <- sqrt(cumsum(km$n.event / km$n.risk^2))
  z <- stats::qnorm(1 - (1 - level) / 2)
  lo <- ifelse(H > 0, H * exp(-z * se / pmax(H, 1e-12)), 0)
  hi <- ifelse(H > 0, H * exp(z * se / pmax(H, 1e-12)), 0)
  lim <- c(0, max(c(km$time, H)))
  graphics::plot(c(0, km$time), c(0, H), type = "n", xlim = lim, ylim = lim, xlab = "Cox-Snell residual",
                 ylab = "Nelson-Aalen cumulative hazard", main = "Cox-Snell plot", ...)
  tt <- c(0, km$time)
  xs <- rep(tt, each = 2)[-1]
  ys_lo <- rep(c(0, lo), each = 2)[-(2 * length(tt))]
  ys_hi <- pmin(rep(c(0, hi), each = 2)[-(2 * length(tt))], lim[2] * 1.05)
  graphics::polygon(c(xs, rev(xs)), c(ys_lo, rev(ys_hi)), col = grDevices::adjustcolor("grey60", 0.35), border = NA)
  graphics::lines(tt, c(0, H), type = "s")
  graphics::abline(0, 1, col = "#1f6fb4", lty = 2)
  graphics::legend("topleft", bty = "n", cex = 0.75, lty = c(1, NA, 2), pch = c(NA, 15, NA), pt.cex = 1.8,
                   col = c("black", grDevices::adjustcolor("grey60", 0.35), "#1f6fb4"),
                   legend = c("Nelson-Aalen", sprintf("%.0f%% confidence band", 100 * level), "Exp(1): line of identity"))
}

#' @export
plot.sd_test <- function(x, ...) {
  message("This test has no plot of its own; plot() on the residuals (the survres object) shows the residual plots.")
  invisible(x)
}

## Martingale residuals against the linear predictor or a covariate, as in
## Therneau, Grambsch & Fleming (1990). The smooth is a natural spline
## regression of the residuals on z; its 95% pointwise band comes from a
## bootstrap over subjects (so repeated rows of one subject move together).
## Under a correct model the mean martingale residual is 0 at every z, so the
## smooth should stay near the dashed zero line; it is drawn in red where the
## band excludes 0.
plot_martingale <- function(x, covariate = NULL, df = 4, nboot = 199, level = 0.95, xlab = NULL, ...) {
  m <- x$martingale
  if (is.null(covariate)) {
    z <- x$risk; lab <- "Linear predictor (log H at median event time)"
  } else if (is.character(covariate)) {
    z <- x$data[[covariate]][x$first_row]; lab <- covariate
  } else {
    z <- covariate; lab <- deparse(substitute(covariate))
  }
  if (!is.null(xlab)) lab <- xlab
  cl <- if (isTRUE(x$recurrent)) x$subject else seq_along(m)
  ok <- is.finite(z) & is.finite(m)
  z <- z[ok]; m <- m[ok]; cl <- cl[ok]
  xs <- seq(min(z), max(z), length.out = 100)
  out <- list(any_outside = FALSE)
  if (length(unique(z)) > df + 1) {
    bz <- suppressWarnings(splines::ns(z, df = df))
    X <- cbind(1, bz); Xs <- cbind(1, stats::predict(bz, xs))
  } else {
    X <- cbind(1, z); Xs <- cbind(1, xs)
  }
  ## per-subject cross products make each bootstrap refit cheap
  g <- match(cl, unique(cl)); G <- max(g)
  XtX <- lapply(split(seq_along(m), g), function(i) crossprod(X[i, , drop = FALSE]))
  Xty <- rowsum(X * m, g, reorder = TRUE)
  solve_b <- function(w) {
    A <- Reduce(`+`, Map(`*`, XtX, w)); b <- colSums(Xty * w)
    tryCatch(solve(A, b), error = function(e) qr.solve(A, b))
  }
  yhat <- as.numeric(Xs %*% solve_b(rep(1, G)))
  if (nboot > 0 && G > 5) {
    bs <- with_seed(x$rseed, vapply(seq_len(nboot), function(b) {
      w <- tabulate(sample.int(G, G, replace = TRUE), G)
      as.numeric(Xs %*% solve_b(w))
    }, numeric(length(xs))))
    ## simultaneous band: the critical value is the `level` quantile of the
    ## bootstrap curves' largest standardized deviation over the whole range
    se <- pmax(apply(bs, 1, stats::sd), 1e-10)
    cmax <- stats::quantile(apply(abs(bs - rowMeans(bs)) / se, 2, max), level)
    lo <- yhat - cmax * se; hi <- yhat + cmax * se
    bad <- lo > 0 | hi < 0
    out$any_outside <- any(bad)
  } else lo <- hi <- yhat
  ## with many rows (e.g. hourly data) single residuals are mostly 0 or 1 and
  ## hide the smooth, so the points are means within 25 bins of z instead
  big <- length(m) > 2000
  main <- if (is.null(covariate)) "Martingale residuals vs linear predictor" else sprintf("Martingale residuals vs %s", lab)
  if (big) {
    br <- unique(stats::quantile(z, seq(0, 1, length.out = 26)))
    b <- cut(z, br, include.lowest = TRUE)
    pz <- tapply(z, b, mean); pm <- tapply(m, b, mean)
    yl <- range(c(pm, lo, hi, 0), na.rm = TRUE)
    graphics::plot(pz, pm, pch = 16, cex = 0.8, col = "grey35", xlim = range(z), ylim = yl + c(-0.05, 0.05) * diff(yl),
                   xlab = lab, ylab = "Martingale residual (mean per bin)", main = main, ...)
  } else {
    ## headroom above the points so the legend does not sit on them
    yl <- range(c(m, lo, hi), na.rm = TRUE); yl[2] <- yl[2] + 0.3 * diff(yl)
    graphics::plot(z, m, pch = 16, cex = 0.6, col = "grey45", ylim = yl, xlab = lab, ylab = "Martingale residual", main = main, ...)
  }
  graphics::abline(h = 0, lty = 2, col = "grey30")
  if (nboot > 0 && G > 5)
    graphics::polygon(c(xs, rev(xs)), c(lo, rev(hi)), col = grDevices::adjustcolor("#1f6fb4", 0.2), border = NA)
  graphics::lines(xs, yhat, col = "#1f6fb4", lwd = 2)
  if (out$any_outside) {
    yo <- ifelse(bad, yhat, NA)
    nb <- c(FALSE, bad[-length(bad)]) | c(bad[-1], FALSE)
    yo[nb] <- yhat[nb]
    graphics::lines(xs, yo, col = "firebrick", lwd = 2.5)
  }
  if (nboot > 0)
    graphics::legend("topright", bty = "o", bg = grDevices::adjustcolor("white", 0.85), box.col = NA, cex = 0.7, lty = c(1, 1, NA), lwd = c(2, 2.5, NA), pch = c(NA, NA, 15),
                     pt.cex = 1.6, col = c("#1f6fb4", "firebrick", grDevices::adjustcolor("#1f6fb4", 0.2)),
                     legend = c(if (big) "Smooth; points are bin means" else "Smooth (should stay at 0)", "Band misses 0", sprintf("%.0f%% simultaneous band", 100 * level)))
  invisible(out)
}
