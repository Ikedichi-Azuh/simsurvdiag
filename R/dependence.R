## Diagnostics 10-14: frailty distribution, unexplained heterogeneity,
## temporal and spatial autocorrelation, cluster-level dependence.

## A per-subject vector from a column name, a per-row vector or a
## per-subject vector.
subject_values <- function(res, x, what = "variable") {
  ns <- nrow(res$response)
  if (is.character(x) && length(x) == 1) {
    if (!x %in% names(res$data)) stop("Column '", x, "' is not in the fitting data.", call. = FALSE)
    return(res$data[[x]][res$first_row])
  }
  if (length(x) == ns) return(x)
  if (length(x) == nrow(res$data)) return(x[res$first_row])
  stop("`", what, "` must be a column name or have one value per subject or per row.", call. = FALSE)
}

## Default cluster: the frailty fit's own cluster variable.
resolve_cluster <- function(res, cluster) {
  if (is.null(cluster)) {
    fp <- frailty_par(res$fit)
    if (is.null(fp)) stop("Give `cluster` (a column name or vector).", call. = FALSE)
    return(factor(fp$cluster[res$first_row]))
  }
  factor(subject_values(res, cluster, "cluster"))
}

## Conditional (frailty = 1) cumulative hazard over each subject's follow-up.
conditional_H <- function(res) {
  resp <- res$row_response
  H1 <- sd_predict(res$fit, res$data, times = resp$time, type = "cumhaz")
  H0 <- ifelse(resp$t0 > 0, sd_predict(res$fit, res$data, times = resp$t0, type = "cumhaz"), 0)
  as.numeric(rowsum(H1 - H0, match(res$id, unique(res$id)), reorder = TRUE))
}

## Empirical Bayes (posterior mean) frailty per cluster given events D and
## conditional cumulative hazard A summed over the cluster.
eb_frailty <- function(D, A, dist, theta) {
  if (dist == "Gamma") return((1 / theta + D) / (1 / theta + A))
  ## LogN: posterior mean of exp(b) by adaptive Gauss-Hermite (see
  ## logn_predictive()); E[e^b] = E[e^b e^{-0 * e^b}] with one extra event
  ## shifts the integrand, so compute the ratio directly.
  b <- rep(0, length(D))
  for (it in 1:50) {
    g <- -b / theta + D - A * exp(b)
    h <- -1 / theta - A * exp(b)
    step <- g / h
    b <- b - step
    if (max(abs(step)) < 1e-10) break
  }
  sdv <- 1 / sqrt(1 / theta + A * exp(b))
  gh <- gauss_hermite(20)
  B <- b + sqrt(2) * outer(sdv, gh$x)
  lw <- -B^2 / (2 * theta) + D * B - A * exp(B)
  lw <- sweep(lw, 2, log(gh$w) + gh$x^2, "+")
  m <- apply(lw, 1, max)
  w <- exp(lw - m)
  rowSums(w * exp(B)) / rowSums(w)
}

## Gauss-Hermite nodes and weights (Golub-Welsch).
gauss_hermite <- function(n) {
  i <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = sqrt(pi) * e$vectors[1, ]^2)
}

## Observed and expected events per subject. For frailty fits the expected
## count is conditional on the cluster's empirical Bayes frailty, so that
## dependence the frailty explains is removed.
subject_OE <- function(res) {
  O <- res$response$status
  fp <- frailty_par(res$fit)
  if (is.null(fp)) return(list(O = O, E = res$coxsnell, z = NULL))
  A <- conditional_H(res)
  cl <- factor(fp$cluster[res$first_row])
  Dk <- tapply(O, cl, sum); Ak <- tapply(A, cl, sum)
  z <- eb_frailty(as.numeric(Dk), as.numeric(Ak), fp$dist, fp$theta)
  list(O = O, E = A * z[as.integer(cl)], z = stats::setNames(z, levels(cl)))
}

## ---------------------------------------------------------------------------
## 14. Cluster-level dependence
## ---------------------------------------------------------------------------

#' Test cluster-level dependence (diagnostic 14)
#'
#' Asks whether subjects in the same cluster (hospital, family, centre) are
#' more alike than the model allows. Two statistics:
#'
#' * dispersion of cluster observed against expected events,
#'   \eqn{\sum_k (O_k - E_k)^2 / E_k}, large when some clusters have
#'   systematically more or fewer events than predicted;
#' * the intraclass correlation of the normal-scale randomized residuals
#'   (one-way ANOVA F statistic), large when residuals cluster.
#'
#' For a frailty fit, expected events are conditional on each cluster's
#' empirical Bayes frailty, so the test asks whether the frailty has absorbed
#' the dependence. When the `survres` object holds refitted simulations
#' (and the fit has no frailty), both statistics are referred to their
#' parametric bootstrap distribution; otherwise to chi-square and F
#' approximations.
#'
#' @inheritParams test_uniformity
#' @param cluster Cluster identifier: a column name of the fitting data or a
#'   vector with one value per subject or per row. Defaults to the frailty
#'   fit's cluster.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' tc <- test_cluster(res, cluster = "hospital")
#' tc
#' plot(tc)
#' @export
test_cluster <- function(res, cluster = NULL) {
  stopifnot(inherits(res, "survres"))
  cl <- resolve_cluster(res, cluster)
  K <- nlevels(cl)
  oe <- subject_OE(res)
  Ok <- as.numeric(tapply(oe$O, cl, sum)); Ek <- as.numeric(tapply(oe$E, cl, sum))
  disp <- sum((Ok - Ek)^2 / Ek)
  icc_F <- function(r) {
    a <- stats::anova(stats::lm(r ~ cl))
    a$`F value`[1]
  }
  frail <- !is.null(frailty_par(res$fit))
  ## For frailty fits, residuals conditional on the EB frailty.
  U <- if (frail) with_seed(res$rseed, randomize_u(1 - exp(-oe$E), oe$O, res$nrand)) else res$u
  Fobs <- mean(apply(U, 2, function(u) icc_F(stats::qnorm(u))))
  if (has_refit_null(res) && !frail && is.null(res$sim$Flist)) {
    Es <- -log(1 - res$sim$Fsim)
    dnull <- vapply(seq_len(ncol(Es)), function(s) {
      o <- tapply(res$sim$Fstatus[, s], cl, sum); e <- tapply(Es[, s], cl, sum)
      sum((o - e)^2 / e)
    }, numeric(1))
    Fnull <- null_avg_stat(res, function(u) icc_F(stats::qnorm(u)))[, 1]
    pd <- mc_p(disp, dnull); pf <- mc_p(Fobs, Fnull)
    note <- sprintf("Null distribution: %d refitted simulations.", length(dnull))
  } else {
    pd <- stats::pchisq(disp, K - 1, lower.tail = FALSE)
    pf <- stats::pf(Fobs, K - 1, nrow(res$response) - K, lower.tail = FALSE)
    note <- if (frail) "Expected events conditional on empirical Bayes frailties; chi-square and F approximations (conservative after shrinkage)."
            else "Chi-square and F approximations; use simulate_residuals(nsim > 0, refit = TRUE) for bootstrap p-values."
  }
  r <- rowMeans(stats::qnorm(U))
  icc <- {
    a <- stats::anova(stats::lm(r ~ cl))
    m <- nrow(res$response) / K
    msb <- a$`Mean Sq`[1]; msw <- a$`Mean Sq`[2]
    max(0, (msb - msw) / (msb + (m - 1) * msw))
  }
  tab <- data.frame(test = c("Cluster O/E dispersion", "Residual intraclass correlation (F)"),
                    statistic = c(disp, Fobs), p.value = c(pd, pf))
  by_cluster <- data.frame(cluster = levels(cl), n = as.integer(table(cl)), observed = Ok, expected = Ek,
                           ratio = Ok / Ek)
  out <- new_sd_test("Cluster-level dependence (diagnostic 14)", tab, cauchy_combine(tab$p.value),
                     details = list(note = c(note, sprintf("%d clusters; residual ICC = %.3f.", K, icc))),
                     extra = by_cluster)
  out$icc <- icc
  class(out) <- c("sd_cluster", class(out))
  out
}

#' @export
plot.sd_cluster <- function(x, ...) {
  b <- x$extra
  b <- b[order(b$ratio), ]
  k <- seq_len(nrow(b))
  lo <- ifelse(b$observed > 0, stats::qchisq(0.025, 2 * b$observed) / 2, 0) / b$expected
  hi <- stats::qchisq(0.975, 2 * (b$observed + 1)) / 2 / b$expected
  graphics::plot(b$ratio, k, pch = 16, xlim = range(c(lo, hi, 1), finite = TRUE), yaxt = "n", ylab = "",
                 xlab = "Observed / expected events", log = if (all(lo > 0)) "x" else "",
                 main = sprintf("Clusters (p = %s)", format.pval(x$p.value, digits = 2)), ...)
  graphics::segments(lo, k, hi, k, col = ifelse(lo > 1 | hi < 1, "firebrick", "grey50"))
  graphics::abline(v = 1, lty = 2)
  if (nrow(b) <= 40) graphics::axis(2, at = k, labels = b$cluster, las = 1, cex.axis = 0.7)
  invisible(x)
}

## ---------------------------------------------------------------------------
## 11. Unexplained heterogeneity
## ---------------------------------------------------------------------------

#' Test for unexplained heterogeneity (diagnostic 11)
#'
#' With clusters, the score test of Commenges and Andersen (1995) for a
#' shared frailty with variance zero: \eqn{T = \sum_k [(O_k - E_k)^2 - O_k]},
#' which has mean about zero under the model and grows with between-cluster
#' heterogeneity. Its p-value is one-sided, from refitted simulations when
#' available and otherwise from a normal approximation with an empirical
#' variance.
#'
#' Without clusters, a likelihood ratio test against the same model with an
#' individual-level gamma frailty (each subject its own cluster), whose
#' variance is identifiable in a parametric model. The test is on the
#' boundary, so its p-value is half the chi-square(1) tail.
#'
#' @inheritParams test_cluster
#' @param cluster Optional cluster identifier (column name or vector).
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' test_heterogeneity(res, cluster = "hospital")
#' @export
test_heterogeneity <- function(res, cluster = NULL) {
  stopifnot(inherits(res, "survres"))
  fit <- res$fit
  if (!is.null(frailty_par(fit)))
    stop("The fit already has a frailty; use check_frailty() and test_cluster().", call. = FALSE)
  if (!is.null(cluster)) {
    cl <- factor(subject_values(res, cluster, "cluster"))
    O <- res$response$status; E <- res$coxsnell
    Ok <- as.numeric(tapply(O, cl, sum)); Ek <- as.numeric(tapply(E, cl, sum))
    terms <- (Ok - Ek)^2 - Ok
    Tobs <- sum(terms)
    if (has_refit_null(res) && is.null(res$sim$Flist)) {
      Es <- -log(1 - res$sim$Fsim)
      Tnull <- vapply(seq_len(ncol(Es)), function(s) {
        o <- tapply(res$sim$Fstatus[, s], cl, sum); e <- tapply(Es[, s], cl, sum)
        sum((o - e)^2 - o)
      }, numeric(1))
      p <- mc_p(Tobs, Tnull)
      note <- sprintf("Null distribution: %d refitted simulations.", length(Tnull))
    } else {
      z <- Tobs / sqrt(sum(terms^2))
      p <- stats::pnorm(z, lower.tail = FALSE)
      note <- "Normal approximation with empirical variance; refitted simulations give exact p-values."
    }
    tab <- data.frame(test = "Commenges-Andersen score test (shared frailty)", statistic = Tobs, p.value = p)
  } else {
    nll0 <- fit_nll(fit)
    need_stpm2(fit, "The individual frailty test in test_heterogeneity()", "give `cluster` for the score test")
    m1 <- refit_call(fit, cluster = res$id, RandDist = "Gamma")
    nll1 <- fit_nll(m1)
    lr <- if (is.na(nll1)) NA_real_ else max(0, 2 * (nll0 - nll1))
    p <- if (is.na(lr)) NA_real_ else 0.5 * stats::pchisq(lr, 1, lower.tail = FALSE)
    theta <- if (is.null(m1)) NA_real_ else exp(m1@fullcoef[["logtheta"]])
    tab <- data.frame(test = "LR test of individual gamma frailty", statistic = lr, p.value = p)
    note <- sprintf("Estimated individual frailty variance: %s. p-value is half the chi-square(1) tail (boundary).",
                    format(signif(theta, 3)))
  }
  new_sd_test("Unexplained heterogeneity (diagnostic 11)", tab, tab$p.value, details = list(note = note))
}

## ---------------------------------------------------------------------------
## 10. Frailty distribution adequacy
## ---------------------------------------------------------------------------

#' Check the frailty distribution (diagnostic 10)
#'
#' For an stpm2 frailty fit (`cluster =`, `RandDist = "Gamma"` or `"LogN"`),
#' compares the empirical Bayes frailties of the clusters with those obtained
#' from data simulated under the fitted model, including its frailty
#' distribution. Empirical Bayes estimates are shrunk, so they are never
#' compared with the frailty distribution itself; comparing like with like
#' avoids that bias. The statistic is the Cramer-von Mises distance between
#' the observed and the pooled simulated frailties, with a Monte Carlo
#' p-value in which each simulated set is compared with the others. The fit with the other frailty distribution
#' is also run and the AICs compared.
#'
#' @inheritParams test_uniformity
#' @param nsim Number of simulated data sets.
#' @examples
#' \donttest{
#' library(rstpm2)
#' d <- sim_cohort(300, seed = 1, frailty_var = 0.5, n_hospital = 10)
#' d$hosp <- as.integer(factor(d$hospital))
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3, cluster = d$hosp, RandDist = "Gamma")
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' check_frailty(res)
#' }
#' @export
check_frailty <- function(res, nsim = 99) {
  stopifnot(inherits(res, "survres"))
  fit <- res$fit
  fp <- frailty_par(fit)
  if (is.null(fp)) stop("check_frailty() needs a frailty fit (stpm2 with `cluster =`).", call. = FALSE)
  resp <- res$row_response
  dat <- res$data
  cl_row <- factor(fp$cluster)
  cl <- cl_row[res$first_row]
  oe <- subject_OE(res)
  z_obs <- sort(oe$z)
  sub <- res$response
  if (isTRUE(res$recurrent)) {
    ## Recurrent events over fixed follow-up: a subject's total event count
    ## given its frailty z is Poisson(z * A), with A its conditional
    ## cumulative hazard, so counts can be drawn directly.
    A <- conditional_H(res)
    Ak <- as.numeric(tapply(A, cl, sum))
    zs <- vapply(seq_len(nsim), function(s) {
      zk <- switch(fp$dist,
                   Gamma = stats::rgamma(length(Ak), shape = 1 / fp$theta, rate = 1 / fp$theta),
                   LogN = exp(stats::rnorm(length(Ak), 0, sqrt(fp$theta))))
      sort(eb_frailty(stats::rpois(length(Ak), zk * Ak), Ak, fp$dist, fp$theta))
    }, numeric(length(z_obs)))
  } else {
  grid <- logH_grid(fit, dat, resp)
  zs <- vapply(seq_len(nsim), function(s) {
    x <- simulate_paths(fit, dat, resp, res$id, grid, draw_censoring(sub, nrow(sub), t0 = sub$t0))
    rows <- attr(x$data, "sd_rows")
    H <- grid_H(grid, rows, x$response$time) - grid_H(grid, rows, x$response$t0)
    Dk <- tapply(x$response$status, cl_row[rows], sum)
    Ak <- tapply(H, cl_row[rows], sum)
    sort(eb_frailty(as.numeric(Dk), as.numeric(Ak), fp$dist, fp$theta))
  }, numeric(length(z_obs)))
  }
  ## Two-sample Cramer-von Mises distance between a set of frailties and the
  ## pooled simulated ones; each simulated set is compared with the pool of
  ## the others (leave one out), so observed and null statistics are alike.
  cvm <- function(z, pool) {
    Fz <- stats::ecdf(z); Fp <- stats::ecdf(pool)
    mean((Fz(pool) - Fp(pool))^2)
  }
  sobs <- cvm(z_obs, c(zs))
  snull <- vapply(seq_len(nsim), function(j) cvm(zs[, j], c(zs[, -j])), numeric(1))
  p <- mc_p(sobs, snull)
  other <- if (fp$dist == "Gamma") "LogN" else "Gamma"
  m2 <- refit_call(fit, RandDist = other)
  aic <- function(f) if (is.na(fit_nll(f))) NA_real_ else 2 * fit_nll(f) + 2 * length(f@fullcoef)
  tab <- data.frame(test = c(sprintf("EB frailties vs simulated (%s)", fp$dist)), statistic = sobs, p.value = p)
  aics <- data.frame(distribution = c(fp$dist, other), variance = c(fp$theta,
                     if (is.na(fit_nll(m2))) NA else exp(m2@fullcoef[["logtheta"]])), AIC = c(aic(fit), aic(m2)))
  out <- new_sd_test("Frailty distribution adequacy (diagnostic 10)", tab, p,
                     details = list(note = sprintf("%d clusters, %d simulated data sets. AIC: %s %.1f, %s %.1f.",
                                                   length(z_obs), nsim, aics$distribution[1], aics$AIC[1],
                                                   aics$distribution[2], aics$AIC[2])),
                     extra = list(aic = aics, observed = z_obs, sim = zs))
  class(out) <- c("sd_frailty", class(out))
  out
}

#' @export
plot.sd_frailty <- function(x, ...) {
  m <- rowMeans(x$extra$sim)
  lo <- apply(x$extra$sim, 1, stats::quantile, 0.025)
  hi <- apply(x$extra$sim, 1, stats::quantile, 0.975)
  z <- x$extra$observed
  lim <- range(c(lo, hi, z))
  graphics::plot(m, z, type = "n", xlim = lim, ylim = lim, xlab = "Expected EB frailty (simulated, sorted)",
                 ylab = "Observed EB frailty (sorted)",
                 main = sprintf("Frailty QQ (p = %s)", format.pval(x$p.value, digits = 2)), ...)
  graphics::polygon(c(m, rev(m)), c(lo, rev(hi)), col = grDevices::adjustcolor("#1f6fb4", 0.2), border = NA)
  graphics::abline(0, 1, lty = 2)
  graphics::points(m, z, pch = 16, col = ifelse(z < lo | z > hi, "firebrick", "black"))
  invisible(x)
}

## ---------------------------------------------------------------------------
## 12. Temporal autocorrelation
## ---------------------------------------------------------------------------

#' Test temporal autocorrelation (diagnostic 12)
#'
#' Orders subjects by a calendar time (date of entry or diagnosis), averages
#' the normal-scale randomized residuals of subjects with the same time, and
#' computes the Durbin-Watson statistic, plus the share of residual variance
#' explained by a smooth spline of calendar time. Under the model the
#' residuals are independent of calendar time, so p-values come from
#' permuting their order. A Durbin-Watson value below 2 means neighbouring subjects in
#' calendar time have similar residuals, for example from an unmodelled
#' calendar trend or epidemic waves.
#'
#' @inheritParams test_uniformity
#' @param time Calendar time: a column name of the fitting data or a vector
#'   with one value per subject or per row.
#' @param nperm Number of permutations.
#' @param df Degrees of freedom of the natural spline for the calendar trend.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' tt <- test_temporal(res, time = "entry_date", nperm = 99)
#' tt
#' plot(tt)
#' @export
test_temporal <- function(res, time, nperm = 999, df = 4) {
  stopifnot(inherits(res, "survres"))
  tv <- as.numeric(subject_values(res, time, "time"))
  ut <- sort(unique(tv))
  gi <- match(tv, ut)
  cnt <- tabulate(gi, length(ut))
  ## vectorized over columns: group means by calendar time, Durbin-Watson,
  ## and R2 of a spline trend from one QR decomposition
  Q <- qr(cbind(1, suppressWarnings(splines::ns(tv, df = df))))
  stats2 <- function(R) {
    R <- as.matrix(R)
    A <- rowsum(R, gi, reorder = TRUE) / cnt
    Am <- sweep(A, 2, colMeans(A))
    dwv <- colSums(diff(A)^2) / colSums(Am^2)
    Rm <- sweep(R, 2, colMeans(R))
    r2 <- 1 - colSums(qr.resid(Q, R)^2) / colSums(Rm^2)
    c(mean(dwv), mean(r2))
  }
  obs <- stats2(res$r)
  nperm_r <- min(res$nrand, 5)
  null <- with_seed(res$rseed, vapply(seq_len(nperm), function(b) {
    o <- sample.int(nrow(res$r))
    stats2(res$r[o, seq_len(nperm_r), drop = FALSE])
  }, numeric(2)))
  p <- c(mc_p(-obs[1], -null[1, ]), mc_p(obs[2], null[2, ]))
  tab <- data.frame(test = c("Durbin-Watson (positive autocorrelation)", sprintf("Smooth calendar trend (R2, spline df %d)", df)),
                    statistic = obs, p.value = p)
  out <- new_sd_test("Temporal autocorrelation (diagnostic 12)", tab, cauchy_combine(p),
                     details = list(note = sprintf("%d distinct times; permutation null (%d). DW near 2 means no autocorrelation.",
                                                   length(ut), nperm)),
                     extra = list(time = tv, r = rowMeans(res$r)))
  class(out) <- c("sd_temporal", class(out))
  out
}

#' @export
plot.sd_temporal <- function(x, lag.max = 20, ...) {
  op <- graphics::par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1))
  on.exit(graphics::par(op))
  tv <- x$extra$time; r <- x$extra$r
  o <- order(tv)
  graphics::plot(tv, r, pch = 16, cex = 0.6, col = "grey45", xlab = "Calendar time",
                 ylab = "Residual r (normal scale)",
                 main = sprintf("Residuals over calendar time (p = %s)", format.pval(x$p.value, digits = 2)), ...)
  graphics::lines(stats::lowess(tv[o], r[o], f = 0.3), col = "firebrick", lwd = 2)
  graphics::abline(h = 0, lty = 2)
  a <- as.numeric(rowsum(r, match(tv, sort(unique(tv))), reorder = TRUE)) / tabulate(match(tv, sort(unique(tv))))
  ac <- stats::acf(a, lag.max = lag.max, plot = FALSE)
  graphics::plot(ac$lag[-1], ac$acf[-1], type = "h", lwd = 2, xlab = "Lag (subjects in time order)",
                 ylab = "Autocorrelation", main = "Residual autocorrelation",
                 ylim = range(c(ac$acf[-1], 2.5 / sqrt(length(a)), -2.5 / sqrt(length(a)))))
  graphics::abline(h = c(-1, 1) * 1.96 / sqrt(length(a)), lty = 2, col = "#1f6fb4")
  graphics::abline(h = 0)
  invisible(x)
}

## ---------------------------------------------------------------------------
## 13. Spatial autocorrelation
## ---------------------------------------------------------------------------

#' Test spatial autocorrelation (diagnostic 13)
#'
#' Moran's I of the normal-scale randomized residuals with inverse-distance
#' weights (or a user-supplied weights matrix), with a permutation p-value.
#' Subjects sharing a location are averaged first. `plot()` maps the
#' residuals and shows the residual semivariogram against its permutation
#' band: a semivariogram rising with distance means nearby subjects have
#' more similar residuals than distant ones.
#'
#' @inheritParams test_uniformity
#' @param coords Coordinates: two column names of the fitting data, or a
#'   two-column matrix with one row per subject or per row.
#' @param W Optional spatial weights matrix over the distinct locations (in
#'   the order of first appearance), replacing inverse-distance weights.
#' @param nperm Number of permutations.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' sp <- test_spatial(res, coords = d[, c("x", "y")], nperm = 99)
#' sp
#' plot(sp)
#' @export
test_spatial <- function(res, coords, W = NULL, nperm = 999) {
  stopifnot(inherits(res, "survres"))
  xy <- if (is.character(coords)) {
    cbind(subject_values(res, coords[1]), subject_values(res, coords[2]))
  } else {
    coords <- as.matrix(coords)
    if (nrow(coords) == nrow(res$data)) coords <- coords[res$first_row, , drop = FALSE]
    coords
  }
  key <- paste(xy[, 1], xy[, 2])
  loc <- match(key, unique(key))
  L <- max(loc)
  xyl <- xy[!duplicated(key), , drop = FALSE]
  if (is.null(W)) {
    D <- as.matrix(stats::dist(xyl))
    W <- ifelse(D > 0, 1 / D, 0)
  }
  S0 <- sum(W)
  moran <- function(a) {
    z <- a - mean(a)
    (L / S0) * sum(z * (W %*% z)) / sum(z^2)
  }
  agg <- function(r) as.numeric(tapply(r, loc, mean))
  obs <- mean(apply(res$r, 2, function(r) moran(agg(r))))
  nr <- min(res$nrand, 5)
  A <- apply(res$r[, seq_len(nr), drop = FALSE], 2, agg)
  null <- with_seed(res$rseed, vapply(seq_len(nperm), function(b) {
    o <- sample.int(L)
    mean(apply(A[o, , drop = FALSE], 2, moran))
  }, numeric(1)))
  p <- mc_p(obs, null)
  tab <- data.frame(test = "Moran's I (inverse distance)", statistic = obs, expected = -1 / (L - 1), p.value = p)
  out <- new_sd_test("Spatial autocorrelation (diagnostic 13)", tab, p,
                     details = list(note = sprintf("%d locations; permutation null (%d).", L, nperm)),
                     extra = list(xy = xyl, r = agg(rowMeans(res$r)), seed = res$rseed))
  class(out) <- c("sd_spatial", class(out))
  out
}

#' @export
plot.sd_spatial <- function(x, nbins = 10, nperm = 199, ...) {
  op <- graphics::par(mfrow = c(1, 2), mar = c(5.5, 4, 2.5, 1))
  on.exit(graphics::par(op))
  xy <- x$extra$xy; r <- x$extra$r
  pal <- grDevices::hcl.colors(11, "Blue-Red 3")
  rc <- pmin(pmax(r, -2.5), 2.5)
  col <- pal[as.integer(cut(rc, seq(-2.5, 2.5, length.out = 12), include.lowest = TRUE))]
  graphics::plot(xy, pch = 21, bg = col, col = "grey30", cex = 0.4 + 0.5 * abs(rc), xlab = "x", ylab = "y",
                 main = sprintf("Residual map (p = %s)", format.pval(x$p.value, digits = 2)), asp = 1, ...)
  graphics::legend("bottom", horiz = TRUE, bty = "n", cex = 0.75, inset = c(0, -0.33), xpd = NA, pch = 21,
                   pt.bg = pal[c(1, 6, 11)], pt.cex = c(1.5, 0.5, 1.5),
                   legend = c("Event later than predicted", "As predicted", "Event earlier than predicted"))
  D <- as.matrix(stats::dist(xy))
  ut <- upper.tri(D)
  d <- D[ut]
  ## Read only up to half the largest distance: beyond it the pairs are
  ## few and mostly corner to corner.
  keep <- d <= max(d) / 2
  ii <- row(D)[ut][keep]; jj <- col(D)[ut][keep]; d <- d[keep]
  bin <- cut(d, seq(0, max(d), length.out = nbins + 1), include.lowest = TRUE)
  npair <- as.numeric(table(bin))
  semiv <- function(a) as.numeric(tapply((a[ii] - a[jj])^2 / 2, bin, mean))
  g0 <- semiv(r)
  gp <- with_seed(x$extra$seed, vapply(seq_len(nperm), function(b) semiv(r[sample.int(length(r))]),
                                       numeric(length(g0))))
  mid <- as.numeric(tapply(d, bin, mean))
  lo <- apply(gp, 1, stats::quantile, 0.025); hi <- apply(gp, 1, stats::quantile, 0.975)
  flat <- stats::var(r)
  out <- g0 < lo | g0 > hi
  vf <- fit_variogram(mid, g0, npair)
  yl <- range(c(g0, lo, hi, if (!is.null(vf)) vf$curve(c(0, max(mid)))))
  graphics::plot(mid, g0, type = "n", xlim = c(0, max(mid)), ylim = yl - c(0.12 * diff(yl), 0),
                 xlab = "Distance between subjects", ylab = "Dissimilarity of residuals")
  graphics::title("Do neighbours have similar residuals?", line = 1.4)
  graphics::polygon(c(mid, rev(mid)), c(lo, rev(hi)), col = grDevices::adjustcolor("#1f6fb4", 0.25), border = NA)
  graphics::abline(h = flat, lty = 2, col = "#1f6fb4")
  if (!is.null(vf)) {
    hh <- seq(0, max(mid), length.out = 200)
    graphics::lines(hh, vf$curve(hh), col = "firebrick", lwd = 2)
    graphics::mtext(sprintf("Fitted exponential: nugget %.2f, sill %.2f, range %.2f",
                            vf$nugget, vf$sill, vf$range), side = 3, line = 0.1, cex = 0.7)
  }
  graphics::points(mid, g0, pch = 16, col = ifelse(out, "firebrick", "black"))
  graphics::legend("bottomright", bty = "n", cex = 0.75,
                   legend = c("No spatial pattern (95% range)", "Fitted variogram", "Outside band"),
                   fill = c(grDevices::adjustcolor("#1f6fb4", 0.25), NA, NA), border = c(NA, NA, NA),
                   lty = c(NA, 1, NA), lwd = c(NA, 2, NA), pch = c(NA, NA, 16), col = c(NA, "firebrick", "firebrick"))
  invisible(x)
}

## Exponential variogram nugget + psill * (1 - exp(-h / a)) by weighted least
## squares (weights: number of pairs / gamma^2, Cressie 1985). The sill is
## where the curve levels off and `range` is the practical range (3a).
fit_variogram <- function(h, g, n) {
  ok <- is.finite(g) & n > 0
  h <- h[ok]; g <- g[ok]; n <- n[ok]
  if (length(h) < 4) return(NULL)
  vg <- function(p, h) exp(p[1]) + exp(p[2]) * (1 - exp(-h / exp(p[3])))
  obj <- function(p) { m <- vg(p, h); sum(n * (g - m)^2 / m^2) }
  p0 <- c(log(min(g) * 0.9), log(max(diff(range(g)), 1e-3 * max(g))), log(max(h) / 4))
  o <- try(stats::optim(p0, obj), silent = TRUE)
  if (inherits(o, "try-error") || o$convergence != 0) return(NULL)
  list(nugget = exp(o$par[1]), sill = exp(o$par[1]) + exp(o$par[2]), range = 3 * exp(o$par[3]),
       curve = function(hh) vg(o$par, hh))
}
