#' Kaplan-Meier curves against the fitted model
#'
#' Overlays the model's expected survival on the Kaplan-Meier estimate,
#' overall or by group. The expected curve is built the same way the
#' Kaplan-Meier estimate is: at each time, the model hazard is averaged over
#' the rows at risk in the group, using each row's current covariate values,
#' and accumulated. This makes the comparison fair under censoring that
#' depends on covariates, and it works for time-varying groups.
#'
#' When the grouping variable changes within a subject (for example heart
#' transplant in `survival::heart`), a Kaplan-Meier by baseline group would
#' carry immortal-time bias. The curves here use counting-process risk sets,
#' so subjects contribute to a group only while they are in it: this is the
#' Simon-Makuch estimator, and the plot is labelled accordingly.
#'
#' Each group's legend entry shows observed and expected events (expected =
#' summed model cumulative hazard over the group's follow-up) and a Poisson
#' test of their ratio. For a categorical variable that is itself in the
#' model, observed equals expected by construction (the score equations),
#' so the curves' shapes over time are what to look at.
#'
#' @param res A `survres` object from [simulate_residuals()].
#' @param by `NULL` for the overall curve, or the name of a variable in the
#'   fitting data. Numeric variables with more than `max_levels` values are
#'   cut at their tertiles.
#' @param max_levels Numeric variables with at most this many distinct
#'   values are treated as categorical.
#' @param ci Draw shaded 95% bands: Kaplan-Meier (Greenwood) and, when
#'   `model = TRUE`, a delta-method band for the model curve.
#' @param model Overlay the model's expected curve and observed/expected
#'   events. Default: on for the overall panel (it shows how well the model
#'   reproduces the observed survival), off for group panels, which show each
#'   group's Kaplan-Meier curve with its band only.
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly, a data frame of observed and expected events by group.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' plot_km(res)
#' plot_km(res, by = "trt")
#' @export
plot_km <- function(res, by = NULL, max_levels = 5, ci = TRUE, model = is.null(by), ...) {
  stopifnot(inherits(res, "survres"))
  dat <- res$data
  resp <- res$row_response
  g <- km_groups(dat, by, max_levels)
  tv <- !is.null(by) && varies_within(g, res$id)
  delayed <- any(resp$t0 > 0)
  km <- if (delayed) {
    survival::survfit(survival::Surv(resp$t0, resp$time, resp$status) ~ g)
  } else survival::survfit(survival::Surv(resp$time, resp$status) ~ g)
  ex <- if (model) expected_band(res, g) else NULL
  oe <- observed_expected(res, g)
  lev <- levels(g)
  cols <- if (length(lev) == 1) "black" else grDevices::hcl.colors(max(3, length(lev)), "Dark 3")[seq_along(lev)]
  kms <- if (length(lev) == 1) list(km) else lapply(seq_along(lev), function(k) km[k])
  main <- if (is.null(by)) { if (model) "Overall: Kaplan-Meier vs model" else "Overall Kaplan-Meier" } else
    sprintf("%s by %s%s", if (tv) "Simon-Makuch" else "Kaplan-Meier", by,
            if (tv) " (time-varying groups)" else "")
  graphics::plot(NA, xlim = c(0, max(resp$time)), ylim = c(0, 1), xlab = "Time",
                 ylab = "Survival probability", main = main, ...)
  mcol <- if (length(lev) == 1) "#1f6fb4" else cols
  for (k in seq_along(lev)) {
    s <- kms[[k]]
    if (ci && !is.null(s$lower)) step_band(c(0, s$time), c(1, s$lower), c(1, s$upper), cols[k])
    if (model && ci) {
      e <- ex[ex$group == lev[k] & is.finite(ex$lower), ]
      graphics::polygon(c(e$time, rev(e$time)), c(e$lower, rev(e$upper)),
                        col = grDevices::adjustcolor(mcol[k], 0.22), border = NA)
    }
  }
  for (k in seq_along(lev)) {
    s <- kms[[k]]
    graphics::lines(c(0, s$time), c(1, s$surv), type = "s", col = cols[k], lwd = 2)
    if (model) {
      e <- ex[ex$group == lev[k], ]
      graphics::lines(e$time, e$surv, col = mcol[k], lwd = 2, lty = 2)
    }
  }
  if (model) {
    leg <- sprintf("%sO/E %d/%.1f, p = %s", if (length(lev) > 1) paste0(lev, ": ") else "",
                   oe$observed, oe$expected, format.pval(oe$p.value, digits = 2))
    compact_legend(c("Kaplan-Meier, 95% CI", "Model, 95% CI", leg),
                   col = c(cols[1], mcol[1], rep(NA, length(leg))), lty = c(1, 2, rep(NA, length(leg))),
                   lwd = c(2, 2, rep(NA, length(leg))),
                   fill = c(grDevices::adjustcolor(cols[1], 0.18), grDevices::adjustcolor(mcol[1], 0.22),
                            rep(NA, length(leg))))
  } else if (!is.null(by)) {
    compact_legend(paste(by, "=", lev), col = cols, lwd = 2, lty = 1)
  }
  invisible(oe)
}

km_groups <- function(dat, by, max_levels) {
  if (is.null(by)) return(factor(rep("All", nrow(dat))))
  if (!by %in% names(dat)) stop("Variable '", by, "' is not in the fitting data.", call. = FALSE)
  x <- dat[[by]]
  if (is.numeric(x) && length(unique(x)) > max_levels) {
    br <- unique(stats::quantile(x, c(0, 1 / 3, 2 / 3, 1), na.rm = TRUE))
    return(cut(x, br, include.lowest = TRUE))
  }
  factor(x)
}

varies_within <- function(g, idv) {
  if (length(unique(idv)) == length(idv)) return(FALSE)
  any(tapply(as.integer(g), idv, function(v) length(unique(v)) > 1))
}

## Default grouping variables: categorical covariates of the model.
default_groups <- function(res, max_levels = 5) {
  vars <- setdiff(all.vars(stats::delete.response(stats::terms(sd_formula(res$fit)))), character())
  vars <- vars[vars %in% names(res$data)]
  keep <- vapply(vars, function(v) {
    x <- res$data[[v]]
    is.factor(x) || is.character(x) || is.logical(x) || length(unique(x)) <= max_levels
  }, logical(1))
  vars[keep]
}

## Model-expected survival by group, risk-set averaged.
expected_curve <- function(res, g, npts = 300, fit = res$fit, tt = NULL) {
  resp <- res$row_response
  grid <- logH_grid(fit, res$data, resp)
  if (is.null(tt)) {
    ev <- sort(unique(resp$time[resp$status == 1]))
    tt <- sort(unique(c(seq(0, max(resp$time), length.out = npts), ev)))
  }
  out <- lapply(levels(g), function(lv) {
    rows <- which(g == lv)
    Hprev <- grid_H(grid, rows, pmax(resp$t0[rows], 0))
    tprev <- 0
    cumH <- numeric(length(tt))
    acc <- 0
    for (j in seq_along(tt)[-1]) {
      s <- tt[j]
      risk <- resp$t0[rows] < s & resp$time[rows] >= s
      if (any(risk)) {
        rr <- rows[risk]
        lo <- pmax(tprev, resp$t0[rr])
        acc <- acc + mean(grid_H(grid, rr, rep(s, length(rr))) - grid_H(grid, rr, lo))
      }
      cumH[j] <- acc
      tprev <- s
    }
    last <- max(resp$time[rows])
    keep <- tt <= last
    data.frame(group = lv, time = tt[keep], surv = exp(-cumH[keep]))
  })
  do.call(rbind, out)
}

observed_expected <- function(res, g) {
  resp <- res$row_response
  Hs <- sd_predict(res$fit, res$data, times = resp$t0, type = "cumhaz")
  He <- sd_predict(res$fit, res$data, times = resp$time, type = "cumhaz")
  O <- tapply(resp$status, g, sum)
  E <- tapply(He - Hs, g, sum)
  p <- vapply(seq_along(O), function(k) stats::poisson.test(O[k], E[k])$p.value, numeric(1))
  data.frame(group = levels(g), observed = as.integer(O), expected = as.numeric(E),
             ratio = as.numeric(O / E), p.value = p)
}

## Shaded band between two step functions sharing the jump times x.
step_band <- function(x, lo, hi, col) {
  ok <- is.finite(lo) & is.finite(hi)
  x <- x[ok]; lo <- lo[ok]; hi <- hi[ok]
  if (length(x) < 2) return(invisible())
  xs <- c(rep(x, each = 2)[-1], x[length(x)])
  ls <- rep(lo, each = 2)
  hs <- rep(hi, each = 2)
  graphics::polygon(c(xs, rev(xs)), c(ls, rev(hs)), col = grDevices::adjustcolor(col, 0.18), border = NA)
}

## Expected curve with a pointwise 95% band by the delta method on the
## log(-log S) scale, using a numerical gradient of the curve with respect to
## the model parameters and the model's covariance matrix.
expected_band <- function(res, g, npts = 120, level = 0.95) {
  fit <- res$fit
  resp <- res$row_response
  tt <- seq(0, max(resp$time), length.out = npts)
  base <- expected_curve(res, g, fit = fit, tt = tt)
  V <- sd_vcov(fit)
  base$lower <- base$upper <- NA_real_
  if (is.null(V) || any(!is.finite(V))) return(base)
  cf <- sd_coef(fit)
  nm <- colnames(V)
  if (!length(nm) || is.null(sd_set_coef(fit, cf))) return(base)
  link <- function(S) log(-log(pmin(pmax(S, 1e-12), 1 - 1e-12)))
  eta0 <- link(base$surv)
  G <- vapply(nm, function(k) {
    h <- 1e-4 * max(1, abs(cf[[k]]))
    c1 <- cf; c1[k] <- cf[[k]] + h
    f1 <- sd_set_coef(fit, c1)
    (link(expected_curve(res, g, fit = f1, tt = tt)$surv) - eta0) / h
  }, numeric(length(eta0)))
  G <- matrix(G, ncol = length(nm))
  se <- sqrt(pmax(rowSums((G %*% V[nm, nm, drop = FALSE]) * G), 0))
  z <- stats::qnorm(1 - (1 - level) / 2)
  ok <- base$surv < 1 & base$surv > 0
  base$lower[ok] <- exp(-exp(eta0[ok] + z * se[ok]))
  base$upper[ok] <- exp(-exp(eta0[ok] - z * se[ok]))
  base
}

## Tight legend: small line spacing and text, split into columns when there
## are many entries so a 10-level factor still fits inside the panel.
compact_legend <- function(legend, ..., max_rows = 6, cex = 0.75) {
  n <- length(legend)
  ncol <- if (n > max_rows) ceiling(n / max_rows) else 1
  graphics::legend("topright", legend = legend, ..., ncol = ncol, bty = "n", cex = cex,
                   y.intersp = 0.85, x.intersp = 0.5, seg.len = 1.5, inset = c(0.01, 0.01),
                   border = NA, text.width = NULL)
}
