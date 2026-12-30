## Diagnostics 6-9 and 15: baseline hazard, functional form, time-varying
## effects, proportional hazards, influence.

## Covariate design matrix (no intercept, no time terms) for the fitting rows.
covariate_matrix <- function(fit, dat = sd_data(fit)) {
  tt <- stats::delete.response(stats::terms(sd_formula(fit)))
  X <- stats::model.matrix(tt, stats::model.frame(tt, dat, na.action = stats::na.pass))
  X[, colnames(X) != "(Intercept)", drop = FALSE]
}

## Variables named on the right-hand side of the model formula.
model_vars <- function(fit, dat = sd_data(fit)) {
  v <- all.vars(stats::delete.response(stats::terms(sd_formula(fit))))
  v[v %in% names(dat)]
}

## rstpm2 silently fits without a frailty when the cluster is embedded in the
## call as a factor object, so clusters are always passed as integer codes.
cluster_codes <- function(x) as.integer(factor(x))

## Negative log-likelihood of a fit, NA when the fit failed or diverged.
fit_nll <- function(fit) {
  if (is.null(fit)) return(NA_real_)
  m <- tryCatch(sd_nll(fit), error = function(e) NA_real_)
  if (!is.finite(m)) NA_real_ else m
}

## Empirical Bayes frailty of each data row's cluster (NULL without frailty).
row_frailty <- function(res) {
  fp <- frailty_par(res$fit)
  if (is.null(fp)) return(NULL)
  so <- subject_OE(res)
  as.numeric(so$z[match(as.character(fp$cluster), names(so$z))])
}

## Functional form for frailty fits, without refits: observed minus expected
## events (expected given each cluster's empirical Bayes frailty) regressed
## on a natural spline of the covariate; under the model the mean is 0 at
## every value, tested by a Wald test with variance robust to clustering.
form_frailty <- function(res, vars, df) {
  fit <- res$fit
  dat <- res$data
  if (is.null(vars))
    vars <- Filter(function(v) is.numeric(dat[[v]]) && length(unique(dat[[v]])) > 5, model_vars(fit, dat))
  so <- subject_OE(res)
  m <- so$O - so$E
  cl <- factor(frailty_par(fit)$cluster[res$first_row])
  rows <- lapply(vars, function(v) {
    z <- dat[[v]][res$first_row]
    B <- suppressWarnings(splines::ns(z, df = df))
    X <- cbind(1, B)
    XtXi <- solve(crossprod(X))
    b <- XtXi %*% crossprod(X, m)
    e <- as.numeric(m - X %*% b)
    Sg <- rowsum(X * e, cl, reorder = FALSE)
    G <- nrow(Sg)
    Vb <- XtXi %*% crossprod(Sg) %*% XtXi * G / max(G - 1, 1)
    k <- seq_len(df) + 1
    w <- tryCatch(as.numeric(t(b[k]) %*% solve(Vb[k, k], b[k])), error = function(err) NA_real_)
    pq <- NA_real_
    if (requireNamespace("quantreg", quietly = TRUE))
      pq <- cauchy_combine(vapply(c(0.25, 0.5, 0.75), function(tau) curvature_p(res$r[, 1], z, tau), numeric(1)))
    ## few clusters: Hotelling-type small-sample correction, F(df, G - df)
    pv <- if (is.na(w)) NA_real_ else if (G > df + 1) {
      stats::pf(w * (G - df) / (df * (G - 1)), df, G - df, lower.tail = FALSE)
    } else NA_real_
    data.frame(term = v, df = df, Wald = w,
               p.value = pv,
               quantile_curvature_p = pq)
  })
  tab <- do.call(rbind, rows)
  out <- new_sd_test("Functional form (diagnostic 7)", tab, cauchy_combine(tab$p.value),
                     details = list(note = c(
                       sprintf("Martingale residuals (expected events given each cluster's frailty) on a natural spline with %d df;", df),
                       sprintf("Wald test robust to clustering (%d clusters, small-sample F correction). A small p-value means the covariate's shape is off.",
                               nlevels(cl)))),
                     extra = list())
  out$res <- res
  out$frailty <- TRUE
  class(out) <- c("sd_form", class(out))
  out
}

no_frailty <- function(fit, what) {
  if (isTRUE(fit@frailty)) stop(what, " is not available for frailty fits yet.", call. = FALSE)
}

## ---------------------------------------------------------------------------
## 9. Proportional hazards
## ---------------------------------------------------------------------------

#' Test proportional hazards (diagnostic 9)
#'
#' Schoenfeld-type residuals computed from the fitted model: at each event
#' time \eqn{t_j}, the covariate vector of the subject who failed minus its
#' expected value over the risk set, weighting each at-risk row by its fitted
#' relative hazard at \eqn{t_j}. Under proportional hazards these residuals
#' are uncorrelated with any function \eqn{g(t)}. The score test of Grambsch
#' and Therneau (1994) for \eqn{\beta_k(t) = \beta_k + \theta_k (g(t) -
#' \bar g)} is reported per covariate and globally. Risk sets use the
#' counting-process rows, so time-varying covariates are handled.
#'
#' `plot()` shows the scaled residuals \eqn{\hat\beta_k + (V_j^{-1} r_j)_k}
#' against time with a smooth: a flat curve means a constant log hazard
#' ratio.
#'
#' @inheritParams test_uniformity
#' @param transform Time transform g: `"km"` (1 - Kaplan-Meier, robust to
#'   outlying times), `"rank"`, `"log"` or `"identity"`.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' ph <- test_ph(res)
#' ph
#' plot(ph)
#' @export
test_ph <- function(res, transform = c("km", "rank", "log", "identity")) {
  stopifnot(inherits(res, "survres"))
  transform <- match.arg(transform)
  fit <- res$fit
  lt <- if (is_stpm2(fit)) fit@Call$link.type else NULL
  if (inherits(fit, "flexsurvreg") && !fit$dlist$name %in% c("exp", "weibullPH", "weibull.quiet", "gompertz", "survspline"))
    warning("The flexsurv distribution is not proportional hazards; the test checks constancy of the covariate effects on the hazard.",
            call. = FALSE)
  if (!is.null(lt) && lt != "PH")
    warning("The fit does not use a PH link; the test checks constancy of the covariate effects on its scale.",
            call. = FALSE)
  resp <- res$row_response
  dat <- res$data
  X <- covariate_matrix(fit, dat)
  p <- ncol(X)
  ev <- which(resp$status == 1)
  tj <- resp$time[ev]
  ## relative hazard of every at-risk row at every event time, from one
  ## prediction over all (row, event time) pairs
  n <- nrow(dat)
  ## frailty fits: each row's relative hazard is scaled by its cluster's
  ## empirical Bayes frailty, so risk sets are weighted conditionally
  zr <- row_frailty(res)
  risks <- lapply(tj, function(t) which(resp$t0 < t & resp$time >= t))
  len <- lengths(risks)
  if (sum(len) <= 2e6 || has_tvc(fit)) {
    allr <- unlist(risks)
    hz <- sd_predict(fit, dat[allr, , drop = FALSE], times = rep(tj, len), type = "hazard")
  } else {
    ## very many pairs (large cohorts): under PH the cumulative hazard on the
    ## per-pattern grid gives the same relative weights more cheaply
    grid <- logH_grid(fit, dat, resp)
    hz <- unlist(lapply(seq_along(tj), function(j) grid_H(grid, risks[[j]], rep(tj[j], len[j]))))
  }
  if (!is.null(zr)) hz <- hz * zr[unlist(risks)]
  grp <- rep(seq_along(tj), len)
  R <- matrix(0, length(ev), p)
  V <- array(0, c(p, p, length(ev)))
  hz_l <- split(hz, grp)
  for (j in seq_along(ev)) {
    risk <- risks[[j]]
    w <- hz_l[[as.character(j)]]
    w <- w / sum(w)
    Xr <- X[risk, , drop = FALSE]
    xbar <- colSums(Xr * w)
    R[j, ] <- X[ev[j], ] - xbar
    Xc <- sweep(Xr, 2, xbar)
    V[, , j] <- crossprod(Xc * sqrt(w))
  }
  g <- switch(transform,
    km = {
      km <- survival::survfit(survival::Surv(resp$t0, resp$time, resp$status) ~ 1)
      1 - stats::stepfun(km$time, c(1, km$surv))(tj)
    },
    rank = rank(tj), log = log(tj), identity = tj)
  ## covariates that are the same for everyone at risk at each event time
  ## (e.g. hour of day when all subjects share the calendar) carry no
  ## information on time-varying effects: drop them, and any column that is
  ## a linear combination of the others within risk sets
  Ifull <- apply(V, c(1, 2), sum)
  dg <- diag(Ifull)
  ok <- dg > 1e-8 * max(dg)
  if (any(ok)) {
    sc <- 1 / sqrt(pmax(dg, 1e-300))
    q <- qr(Ifull[ok, ok, drop = FALSE] * outer(sc[ok], sc[ok]), tol = 1e-7)
    ok[ok] <- seq_len(sum(ok)) %in% q$pivot[seq_len(q$rank)]
  }
  dropped <- colnames(X)[!ok]
  X <- X[, ok, drop = FALSE]; R <- R[, ok, drop = FALSE]; V <- V[ok, ok, , drop = FALSE]
  p <- ncol(X)
  gc <- g - mean(g)
  U <- colSums(R * gc)
  Vu <- apply(V * rep(gc^2, each = p * p), c(1, 2), sum)
  ## the score test uses the full information for beta as well; with the
  ## stpm2 estimate we use the conditional form (Grambsch and Therneau)
  Itot <- apply(V, c(1, 2), sum)
  ## variance of U adjusting for estimation of beta
  Vg <- apply(V * rep(gc, each = p * p), c(1, 2), sum)
  Vadj <- Vu - Vg %*% solve(Itot, t(Vg))
  chi_k <- U^2 / diag(Vadj)
  chi_g <- tryCatch(as.numeric(t(U) %*% solve(Vadj, U)), error = function(e) NA_real_)
  tab <- data.frame(term = c(colnames(X), "GLOBAL"), chisq = c(chi_k, chi_g), df = c(rep(1, p), p))
  tab$p.value <- stats::pchisq(tab$chisq, tab$df, lower.tail = FALSE)
  beta <- sd_coef(fit)[colnames(X)]
  scaled <- t(vapply(seq_along(ev), function(j) {
    ## Grambsch-Therneau approximation: beta + n_events * I^-1 r_j
    as.numeric(beta + length(ev) * solve(Itot, R[j, ]))
  }, numeric(p)))
  scaled <- matrix(scaled, ncol = p, dimnames = list(NULL, colnames(X)))
  out <- new_sd_test("Proportional hazards (diagnostic 9)", tab, tab$p.value[nrow(tab)],
                     details = list(note = c(sprintf("Time transform: %s. Schoenfeld-type residuals from the fitted model%s.",
                                                   transform, if (is.null(zr)) "" else
                                                     ", risk sets weighted by empirical Bayes frailties"),
                                    if (length(dropped)) paste0("Not testable (same for everyone at risk at each time, or redundant): ",
                                                                paste(dropped, collapse = ", "), "."))),
                     extra = list(time = tj, g = g, scaled = scaled, beta = beta))
  class(out) <- c("sd_ph", class(out))
  out
}

#' @export
plot.sd_ph <- function(x, terms = NULL, ...) {
  sc <- x$extra$scaled
  tj <- x$extra$time
  terms <- if (is.null(terms)) colnames(sc) else terms
  if (length(terms) > 1) {
    op <- graphics::par(mfrow = c(ceiling(length(terms) / 2), min(2, length(terms))), mar = c(4, 4, 2.5, 1))
    on.exit(graphics::par(op))
  }
  for (k in terms) {
    y <- sc[, k]
    pv <- x$table$p.value[x$table$term == k]
    o <- order(tj)
    graphics::plot(tj, y, pch = 16, cex = 0.6, col = "grey45", xlab = "Time", ylab = paste("Beta(t) for", k),
                   main = sprintf("%s (p = %s)", k, format.pval(pv, digits = 2)), log = if (all(tj > 0)) "x" else "", ...)
    lw <- stats::lowess(log(tj[o]), y[o], f = 2 / 3)
    graphics::lines(exp(lw$x), lw$y, col = "firebrick", lwd = 2)
    graphics::abline(h = x$extra$beta[[k]], lty = 2, col = "grey30")
  }
  invisible(x)
}

## ---------------------------------------------------------------------------
## 8. Time-varying effects
## ---------------------------------------------------------------------------

#' Check for time-varying covariate effects (diagnostic 8)
#'
#' Refits the model once per covariate, adding a time-varying effect
#' `tvc = list(var = df)` (an interaction of the covariate with a natural
#' spline in log time), and compares it with the original fit by a likelihood
#' ratio test. Factors with two levels are entered through a 0/1 indicator.
#' `plot()` shows the hazard ratio over time from each time-varying fit with
#' its 95% interval, against the constant hazard ratio of the original fit.
#'
#' Complements [test_ph()]: that test says whether any departure exists;
#' this shows its shape and size and how many `tvc` degrees of freedom it
#' needs.
#'
#' @inheritParams test_uniformity
#' @param vars Covariates to check; default every model covariate that is
#'   numeric or a two-level factor.
#' @param df Spline degrees of freedom for the time-varying effect.
#' @examples
#' \donttest{
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' tv <- check_tvc(res, vars = "trt")
#' tv
#' plot(tv)
#' }
#' @export
check_tvc <- function(res, vars = NULL, df = 1) {
  stopifnot(inherits(res, "survres"))
  fit <- res$fit
  need_stpm2(fit, "check_tvc()", "use test_ph() for other models")
  dat <- res$data
  if (is.null(vars)) {
    vars <- Filter(function(v) is.numeric(dat[[v]]) || nlevels(factor(dat[[v]])) == 2, model_vars(fit, dat))
  }
  existing <- eval(fit@Call$tvc)
  nll0 <- fit_nll(fit)
  rows <- list(); fits <- list()
  for (v in vars) {
    d <- dat
    tv <- v
    if (!is.numeric(d[[v]])) {
      lev <- levels(factor(d[[v]]))
      tv <- paste0(".tvc_", v)
      d[[tv]] <- as.numeric(factor(d[[v]], levels = lev) == lev[2])
    }
    tvc <- c(existing, stats::setNames(list(df), tv))
    f1 <- refit_call(fit, data = d, tvc = tvc)
    nll1 <- fit_nll(f1)
    lr <- if (is.na(nll1)) NA_real_ else max(0, 2 * (nll0 - nll1))
    rows[[v]] <- data.frame(term = v, df = df, LR = lr,
                            p.value = if (is.na(lr)) NA_real_ else stats::pchisq(lr, df, lower.tail = FALSE),
                            note = if (is.na(nll1)) "time-varying fit did not converge" else "")
    fits[[v]] <- list(fit = f1, data = d, tvar = tv)
  }
  tab <- do.call(rbind, rows)
  out <- new_sd_test("Time-varying effects (diagnostic 8)", tab, cauchy_combine(tab$p.value),
                     details = list(note = sprintf("Likelihood ratio tests of tvc = %d df against the fitted model.", df)),
                     extra = fits)
  out$res <- res
  class(out) <- c("sd_tvc", class(out))
  out
}

#' @export
plot.sd_tvc <- function(x, ...) {
  res <- x$res
  vars <- names(x$extra)
  ok <- vapply(vars, function(v) !is.null(x$extra[[v]]$fit) && !is.na(fit_nll(x$extra[[v]]$fit)), logical(1))
  vars <- vars[ok]
  if (!length(vars)) return(invisible(x))
  if (length(vars) > 1) {
    op <- graphics::par(mfrow = c(ceiling(length(vars) / 2), min(2, length(vars))), mar = c(4, 4, 2.5, 1))
    on.exit(graphics::par(op))
  }
  resp <- res$response
  tt <- exp(seq(log(max(min(resp$time[resp$status == 1]), 1e-8)), log(max(resp$time)), length.out = 80))
  for (v in vars) {
    e <- x$extra[[v]]
    d <- e$data
    base <- typical_row(d)
    nd <- base[rep(1, length(tt)), , drop = FALSE]
    nd[[res$fit@timeVar]] <- tt
    if (!is.null(res$fit@time0Var) && nzchar(res$fit@time0Var)) nd[[res$fit@time0Var]] <- 0
    x0 <- d[[v]]
    if (is.numeric(x0) && e$tvar == v) {
      lo <- if (length(unique(x0)) == 2) min(x0) else stats::median(x0)
      hi <- if (length(unique(x0)) == 2) max(x0) else lo + 1
      nd[[v]] <- lo
      expo <- function(z) { z[[v]] <- hi; z }
      lab <- if (length(unique(x0)) == 2) sprintf("%s: %s vs %s", v, hi, lo) else sprintf("%s: per unit", v)
    } else {
      lev <- levels(factor(x0))
      nd[[v]] <- factor(lev[1], levels = lev); nd[[e$tvar]] <- 0
      expo <- function(z) { z[[v]] <- factor(lev[2], levels = lev); z[[e$tvar]] <- 1; z }
      lab <- sprintf("%s: %s vs %s", v, lev[2], lev[1])
    }
    hr <- tryCatch(suppressWarnings(rstpm2::predict(e$fit, newdata = nd, type = "hr", var = v, exposed = expo,
                                                    se.fit = TRUE)), error = function(err) NULL)
    if (is.null(hr)) next
    hr0 <- exp(res$fit@fullcoef[grep(paste0("^", v), names(res$fit@fullcoef))][1])
    yl <- range(c(hr$lower, hr$upper, hr0), finite = TRUE)
    pv <- x$table$p.value[x$table$term == v]
    graphics::plot(tt, hr$Estimate, type = "n", log = "xy", ylim = yl, xlab = "Time", ylab = "Hazard ratio",
                   main = sprintf("%s (p = %s)", lab, format.pval(pv, digits = 2)), ...)
    graphics::polygon(c(tt, rev(tt)), c(hr$lower, rev(hr$upper)), col = grDevices::adjustcolor("#1f6fb4", 0.2),
                      border = NA)
    graphics::lines(tt, hr$Estimate, lwd = 2, col = "#1f6fb4")
    graphics::abline(h = hr0, lty = 2, col = "grey30")
    graphics::abline(h = 1, col = "grey70")
  }
  invisible(x)
}

## A typical covariate profile: medians for numbers, the commonest level for
## factors and characters.
typical_row <- function(d) {
  out <- d[1, , drop = FALSE]
  for (v in names(d)) {
    x <- d[[v]]
    if (is.numeric(x)) out[[v]] <- stats::median(x, na.rm = TRUE)
    else if (is.factor(x)) out[[v]] <- factor(names(which.max(table(x))), levels = levels(x))
    else out[[v]] <- names(which.max(table(x)))
  }
  out
}

## ---------------------------------------------------------------------------
## 7. Functional form
## ---------------------------------------------------------------------------

#' Check the functional form of continuous covariates (diagnostic 7)
#'
#' For each continuous covariate entered linearly: a likelihood ratio test of
#' the linear term against a natural spline with `df` degrees of freedom, and
#' a plot of martingale residuals against the covariate with a smooth and the
#' fitted spline's shape (log hazard ratio relative to the median), both of
#' which should be flat or linear when the linear form is right. The
#' randomized residuals' quartiles against the covariate are tested for
#' curvature by quantile regression when quantreg is installed.
#'
#' @inheritParams test_uniformity
#' @param vars Continuous covariates to check; default every numeric
#'   covariate with more than 5 distinct values.
#' @param df Degrees of freedom of the alternative spline.
#' @examples
#' \donttest{
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' ff <- check_functional_form(res)
#' ff
#' plot(ff)
#' }
#' @export
check_functional_form <- function(res, vars = NULL, df = 3) {
  stopifnot(inherits(res, "survres"))
  fit <- res$fit
  if (!is.null(frailty_par(fit))) return(form_frailty(res, vars, df))
  dat <- res$data
  if (is.null(vars)) {
    vars <- Filter(function(v) is.numeric(dat[[v]]) && length(unique(dat[[v]])) > 5, model_vars(fit, dat))
  }
  nll0 <- fit_nll(fit)
  rows <- list(); fits <- list()
  f0 <- sd_formula(fit)
  for (v in vars) {
    f1 <- stats::update(f0, stats::as.formula(sprintf(". ~ . - %s + splines::ns(%s, df = %d)", v, v, df)))
    environment(f1) <- environment(f0)
    m1 <- refit_call(fit, formula = f1)
    nll1 <- fit_nll(m1)
    lr <- if (is.na(nll1)) NA_real_ else max(0, 2 * (nll0 - nll1))
    pq <- NA_real_
    if (requireNamespace("quantreg", quietly = TRUE)) {
      z <- dat[[v]][res$first_row]
      pq <- cauchy_combine(vapply(c(0.25, 0.5, 0.75), function(tau)
        curvature_p(res$r[, 1], z, tau), numeric(1)))
    }
    rows[[v]] <- data.frame(term = v, df = df - 1, LR = lr,
                            p.value = if (is.na(lr)) NA_real_ else stats::pchisq(lr, df - 1, lower.tail = FALSE),
                            quantile_curvature_p = pq)
    fits[[v]] <- m1
  }
  tab <- do.call(rbind, rows)
  out <- new_sd_test("Functional form (diagnostic 7)", tab, cauchy_combine(tab$p.value),
                     details = list(note = sprintf("LR: linear vs natural spline with %d df.", df)),
                     extra = fits)
  out$res <- res
  class(out) <- c("sd_form", class(out))
  out
}

## Quantile-regression test of curvature: linear vs B-spline (df 4) fit of
## residual quantile on z.
curvature_p <- function(r, z, tau) {
  ok <- is.finite(r) & is.finite(z)
  r <- r[ok]; z <- z[ok]
  f0 <- tryCatch(quantreg::rq(r ~ z, tau = tau), error = function(e) NULL)
  f1 <- tryCatch(quantreg::rq(r ~ splines::bs(z, df = 4), tau = tau), error = function(e) NULL)
  if (is.null(f0) || is.null(f1)) return(NA_real_)
  a <- tryCatch(suppressWarnings(quantreg::anova.rq(f1, f0)), error = function(e) NULL)
  if (is.null(a)) return(NA_real_)
  a$table$pvalue[1]
}

#' @export
plot.sd_form <- function(x, ...) {
  res <- x$res
  vars <- x$table$term
  if (isTRUE(x$frailty)) {
    if (length(vars) > 1) {
      op <- graphics::par(mfrow = c(ceiling(length(vars) / 2), min(2, length(vars))), mar = c(4, 4, 2.5, 1))
      on.exit(graphics::par(op))
    }
    for (v in vars) plot_martingale(res, covariate = v, ...)
    return(invisible(x))
  }
  if (length(vars) > 1) {
    op <- graphics::par(mfrow = c(ceiling(length(vars) / 2), min(2, length(vars))), mar = c(4, 4, 2.5, 1))
    on.exit(graphics::par(op))
  }
  for (v in vars) {
    z <- res$data[[v]][res$first_row]
    m <- res$martingale
    pv <- x$table$p.value[x$table$term == v]
    graphics::plot(z, m, pch = 16, cex = 0.6, col = "grey55", xlab = v, ylab = "Martingale residual",
                   main = sprintf("%s: linear vs spline (p = %s)", v, format.pval(pv, digits = 2)), ...)
    o <- order(z)
    lw <- stats::lowess(z[o], m[o], f = 2 / 3)
    graphics::lines(lw, col = "firebrick", lwd = 2)
    graphics::abline(h = 0, lty = 2, col = "grey30")
  }
  invisible(x)
}

## ---------------------------------------------------------------------------
## 6. Baseline hazard
## ---------------------------------------------------------------------------

#' Check the baseline hazard specification (diagnostic 6)
#'
#' Refits the model with 1 to `max_df` spline degrees of freedom for the
#' baseline log cumulative hazard and reports AIC and BIC (events as the BIC
#' sample size), marking the fitted df. Then compares observed with expected
#' events over time bands pooled across covariates, the direct check that
#' the baseline shape matches the data over time.
#'
#' @inheritParams test_uniformity
#' @param max_df Largest baseline df to try.
#' @param bands Number of time bands for the observed/expected check.
#' @examples
#' \donttest{
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' b <- check_baseline(res, max_df = 4)
#' b
#' plot(b)
#' }
#' @export
check_baseline <- function(res, max_df = 6, bands = 6) {
  stopifnot(inherits(res, "survres"))
  fit <- res$fit
  nev <- sum(res$response$status)
  row_for <- function(m, label, fitted) {
    nll <- fit_nll(m)
    np <- if (is.null(m)) NA else length(sd_coef(m))
    data.frame(model = label, parameters = np, minus2loglik = 2 * nll, AIC = 2 * nll + 2 * np,
               BIC = 2 * nll + log(nev) * np, fitted = fitted)
  }
  cur <- NA
  aic <- if (is_stpm2(fit)) {
    cur <- fit@Call$df
    if (is.null(cur)) cur <- NA
    lapply(seq_len(max_df), function(k) {
      m <- if (!is.na(cur) && k == cur) fit else refit_call(fit, df = k)
      row_for(m, sprintf("df = %d", k), !is.na(cur) && k == cur)
    })
  } else if (inherits(fit, "flexsurvreg") && identical(fit$dlist$name, "survspline")) {
    ## flexsurvspline: k internal knots = df - 1
    cur <- length(fit$knots) - 1
    lapply(seq_len(max_df), function(k) {
      m <- if (k == cur) fit else refit_call(fit, k = k - 1)
      row_for(m, sprintf("df = %d", k), k == cur)
    })
  } else if (inherits(fit, "flexsurvreg")) {
    ## other flexsurv fits: compare baseline distributions
    cur <- fit$dlist$name
    dists <- c("exp", "weibull", "gompertz", "lnorm", "llogis", "gengamma")
    lapply(dists, function(d) {
      m <- if (identical(d, cur) || (d == "weibull" && cur == "weibull.quiet")) fit else refit_call(fit, dist = d)
      row_for(m, d, identical(d, cur) || (d == "weibull" && cur == "weibull.quiet"))
    })
  } else NULL
  aic <- if (length(aic)) do.call(rbind, aic) else NULL
  oe <- calibrate_cumhaz(res, groups = 1, bands = bands)
  tb <- oe$table[, c("band", "observed", "expected", "ratio", "p.value")]
  ## pooled over covariates the bands share one constraint (total O = E)
  oe$extra$df <- max(1, nrow(tb) - 1)
  oe$p.value <- stats::pchisq(oe$extra$chisq, oe$extra$df, lower.tail = FALSE)
  best <- if (!is.null(aic) && any(is.finite(aic$AIC))) aic$model[which.min(aic$AIC)] else NA
  out <- new_sd_test("Baseline hazard specification (diagnostic 6)", tb, oe$p.value,
                     details = list(note = c(
                       sprintf("Observed vs expected events by time band; chi-square %.2f on %d df.",
                               oe$extra$chisq, oe$extra$df),
                       if (!is.na(best)) sprintf("Lowest AIC: %s (fitted: %s); see $extra for the AIC/BIC table.", best,
                                                 aic$model[aic$fitted][1])
                       else "The baseline is nonparametric (Cox model): only the observed/expected check applies.")),
                     extra = aic)
  class(out) <- c("sd_baseline", class(out))
  out
}

#' @export
plot.sd_baseline <- function(x, ...) {
  a <- x$extra
  op <- graphics::par(mfrow = c(1, if (is.null(a)) 1 else 2), mar = c(4, 4, 2.5, 1))
  on.exit(graphics::par(op))
  if (!is.null(a) && any(is.finite(a$AIC))) {
    k <- seq_len(nrow(a))
    graphics::plot(k, a$AIC, type = "b", pch = 16, xaxt = "n", xlab = "Baseline", ylab = "Information criterion",
                   ylim = range(c(a$AIC, a$BIC), na.rm = TRUE), main = "AIC and BIC by baseline", ...)
    graphics::axis(1, at = k, labels = sub("^df = ", "", a$model), cex.axis = 0.8)
    graphics::lines(k, a$BIC, type = "b", pch = 1, lty = 2)
    if (any(a$fitted)) graphics::abline(v = k[a$fitted], col = "#1f6fb4", lty = 3)
    graphics::legend("right", legend = c("AIC", "BIC", "fitted"), lty = c(1, 2, 3), pch = c(16, 1, NA),
                     col = c("black", "black", "#1f6fb4"), bty = "n", cex = 0.75, y.intersp = 0.85, seg.len = 1.5)
  }
  t <- x$table
  k <- seq_len(nrow(t))
  lo <- stats::qchisq(0.025, 2 * t$observed) / 2 / t$expected
  hi <- stats::qchisq(0.975, 2 * (t$observed + 1)) / 2 / t$expected
  graphics::plot(k, t$ratio, pch = 16, ylim = range(c(lo, hi, 1), finite = TRUE), xaxt = "n", xlab = "Time band",
                 ylab = "Observed / expected events",
                 main = sprintf("O/E over time (p = %s)", format.pval(x$p.value, digits = 2)))
  graphics::axis(1, at = k, labels = t$band, cex.axis = 0.7)
  graphics::segments(k, lo, k, hi)
  graphics::abline(h = 1, lty = 2, col = "grey30")
  invisible(x)
}

## ---------------------------------------------------------------------------
## 15. Influence
## ---------------------------------------------------------------------------

#' Influential observations (diagnostic 15)
#'
#' One-step approximations to the change in the estimates when each subject
#' is left out: \eqn{\Delta\hat\beta_{(i)} \approx -V U_i}, where \eqn{U_i}
#' is the subject's contribution to the score (summed over the subject's
#' rows) and \eqn{V} the estimated covariance matrix. Reports, per subject,
#' the likelihood displacement \eqn{LD_i \approx U_i^\top V U_i} and dfbeta
#' for every covariate, and flags subjects with \eqn{LD_i > 4p/n}, the
#' usual rule of thumb for Cook's distance (\eqn{D_i = LD_i / p > 4/n}). `exact = k` refits without each
#' of the `k` most influential subjects to check the approximation.
#'
#' For frailty fits the likelihood does not split into subject terms, so
#' each cluster (e.g. animal) is left out in turn and the model refitted
#' exactly. Reported per cluster: the change in each covariate coefficient,
#' that change in standard errors, the change in the frailty variance, and
#' Cook's distance \eqn{D = \Delta\beta^\top V^{-1} \Delta\beta / p}, flagged
#' above \eqn{4/G} (G clusters). Clusters beyond `max_clusters` (largest
#' event counts first) are not refitted.
#'
#' For recurrent-event fits without a frailty, influence is summed per
#' subject.
#'
#' @inheritParams test_uniformity
#' @param exact Number of top subjects to refit exactly.
#' @param max_clusters Frailty fits: most clusters to refit.
#' @param parallel Frailty fits: run the refits in parallel, as in [simulate_residuals()].
#' @param progress Frailty fits: print refit progress.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' inf <- influence_survres(res)
#' inf
#' plot(inf)
#' @export
influence_survres <- function(res, exact = 0, max_clusters = 30, parallel = FALSE,
                              progress = interactive()) {
  stopifnot(inherits(res, "survres"))
  fit <- res$fit
  if (!is.null(frailty_par(fit)))
    return(influence_frailty(res, max_clusters = max_clusters, parallel = parallel, progress = progress))
  dat <- res$data
  resp <- res$row_response
  cf <- sd_coef(fit)
  V <- sd_vcov(fit)
  nm <- colnames(V)
  ## per-row log-likelihood: d log h(t) - (H(t) - H(t0))
  ll_rows <- function(f) {
    h <- sd_predict(f, dat, times = resp$time, type = "hazard")
    H1 <- sd_predict(f, dat, times = resp$time, type = "cumhaz")
    H0 <- sd_predict(f, dat, times = resp$t0, type = "cumhaz")
    resp$status * log(pmax(h, 1e-300)) - (H1 - H0)
  }
  Urow <- if (inherits(fit, "coxph")) {
    ## Cox model: score residuals of the partial likelihood
    u <- as.matrix(stats::residuals(fit, type = "score"))
    colnames(u) <- names(stats::coef(fit))
    u[, nm, drop = FALSE]
  } else {
    vapply(nm, function(k) {
      hstep <- 1e-5 * max(1, abs(cf[[k]]))
      c1 <- cf; c1[k] <- cf[[k]] + hstep
      c2 <- cf; c2[k] <- cf[[k]] - hstep
      (ll_rows(sd_set_coef(fit, c1)) - ll_rows(sd_set_coef(fit, c2))) / (2 * hstep)
    }, numeric(nrow(dat)))
  }
  Urow <- matrix(Urow, ncol = length(nm), dimnames = list(NULL, nm))
  unit <- if (isTRUE(res$recurrent)) res$subject else res$id
  sid <- match(unit, unique(unit))
  U <- rowsum(Urow, sid, reorder = TRUE)
  dfb <- -U %*% V
  LD <- rowSums((U %*% V) * U)
  p <- length(nm)
  ids <- unique(unit)
  ## rule of thumb as for Cook's distance (D = LD / p > 4 / n)
  cut <- 4 * p / length(ids)
  tab <- data.frame(id = ids, LD = LD, flagged = LD > cut)
  by_subject <- tab
  covs <- intersect(colnames(covariate_matrix(fit, dat)), nm)
  tab <- cbind(tab, stats::setNames(as.data.frame(dfb[, covs, drop = FALSE]), paste0("dfbeta.", covs)))
  tab <- tab[order(-tab$LD), , drop = FALSE]
  if (exact > 0) {
    top <- utils::head(tab$id, exact)
    ex <- t(vapply(top, function(i) {
      keep <- unit != i
      d <- dat[keep, , drop = FALSE]
      m <- refit_call(fit, data = d)
      if (is.null(m)) return(rep(NA_real_, length(covs)))
      sd_coef(m)[covs] - cf[covs]
    }, numeric(length(covs))))
    ex <- matrix(ex, ncol = length(covs))
    tab[seq_along(top), paste0("exact.", covs)] <- ex
  }
  rownames(tab) <- NULL
  out <- new_sd_test("Influential observations (diagnostic 15)", utils::head(tab, 10), NULL,
                     details = list(note = sprintf("%d subject(s) with likelihood displacement above %.3g (4p/n, p = %d parameters). Full table in $extra.",
                                                   sum(tab$flagged), cut, p)),
                     extra = tab)
  out$cut <- cut
  out$by_subject <- by_subject
  class(out) <- c("sd_influence", class(out))
  out
}

#' @export
plot.sd_influence <- function(x, label = 5, ...) {
  tab <- x$by_subject
  k <- seq_len(nrow(tab))
  cook <- isTRUE(x$cook)
  graphics::plot(k, tab$LD, type = "h", lwd = if (cook) 3 else 1, col = ifelse(tab$flagged, "firebrick", "grey50"),
                 xlab = if (cook) "Cluster" else "Subject",
                 ylab = if (cook) "Cook's distance (leave-one-out refit)" else "Likelihood displacement",
                 main = if (cook) "Influence by cluster" else "Influence by subject",
                 ylim = c(0, max(c(tab$LD, x$cut), na.rm = TRUE) * 1.1), ...)
  graphics::abline(h = x$cut, lty = 2, col = "grey30")
  top <- utils::head(order(-tab$LD), label)
  graphics::text(k[top], tab$LD[top], labels = tab$id[top], pos = 3, cex = 0.75, xpd = TRUE)
  invisible(x)
}

## Leave-one-cluster-out refits for frailty fits.
influence_frailty <- function(res, max_clusters = 30, parallel = FALSE, progress = FALSE) {
  fit <- res$fit
  fp <- frailty_par(fit)
  dat <- res$data
  cl <- fp$cluster
  cf <- fit@fullcoef
  covs <- intersect(colnames(covariate_matrix(fit, dat)), names(cf))
  V <- as.matrix(stats::vcov(fit))[covs, covs, drop = FALSE]
  se <- sqrt(diag(V))
  ev <- tapply(res$row_response$status, cl, sum)
  ids <- names(sort(-ev))
  ids <- ids[order(-ev[ids])]
  skipped <- character(0)
  if (length(ids) > max_clusters) { skipped <- ids[-seq_len(max_clusters)]; ids <- ids[seq_len(max_clusters)] }
  one <- function(i) {
    keep <- as.character(cl) != i
    m <- refit_call(fit, data = dat[keep, , drop = FALSE], cluster = cl[keep])
    if (is.null(m) || is.na(fit_nll(m))) return(rep(NA_real_, length(covs) + 1))
    c(m@fullcoef[covs] - cf[covs], m@fullcoef[["logtheta"]] - cf[["logtheta"]])
  }
  out <- run_refits(as.list(ids), one, parallel, progress, what = "Refitting without each cluster")
  D <- matrix(unlist(out), ncol = length(covs) + 1, byrow = TRUE)
  db <- D[, seq_along(covs), drop = FALSE]
  p <- length(covs)
  cook <- vapply(seq_len(nrow(db)), function(k)
    if (anyNA(db[k, ])) NA_real_ else as.numeric(t(db[k, ]) %*% solve(V, db[k, ])) / p, numeric(1))
  G <- length(unique(cl))
  cut <- 4 / G
  tab <- data.frame(id = ids, events = as.numeric(ev[ids]), cook = cook, flagged = !is.na(cook) & cook > cut,
                    theta_ratio = exp(D[, ncol(D)]))
  tab <- cbind(tab, stats::setNames(as.data.frame(db), paste0("dfbeta.", covs)),
               stats::setNames(as.data.frame(sweep(db, 2, se, "/")), paste0("dfbetas.", covs)))
  tab <- tab[order(-tab$cook), , drop = FALSE]
  rownames(tab) <- NULL
  nfail <- sum(is.na(tab$cook))
  shown <- tab[, c("id", "events", "cook", "flagged", "theta_ratio"), drop = FALSE]
  if (p) {
    big <- apply(abs(tab[, paste0("dfbetas.", covs), drop = FALSE]), 1, function(z)
      if (all(is.na(z))) NA_character_ else covs[which.max(z)])
    shown$largest_change <- big
    shown$in_SE <- apply(abs(tab[, paste0("dfbetas.", covs), drop = FALSE]), 1, function(z)
      if (all(is.na(z))) NA_real_ else max(z))
  }
  out <- new_sd_test("Influential clusters (diagnostic 15)", utils::head(shown, 10), NULL,
                     details = list(note = c(
                       sprintf("Each of %d clusters left out and the model refitted. %d with Cook's distance above %.3g (4/G).",
                               length(ids), sum(tab$flagged), cut),
                       "theta_ratio: frailty variance without the cluster / with it. in_SE: largest coefficient change, in standard errors.",
                       if (nfail) sprintf("%d refit(s) failed.", nfail),
                       if (length(skipped)) sprintf("%d clusters with fewest events not refitted (max_clusters = %d).",
                                                    length(skipped), max_clusters),
                       "Full table in $extra.")),
                     extra = tab)
  out$cut <- cut
  out$by_subject <- data.frame(id = tab$id, LD = tab$cook, flagged = tab$flagged)
  out$cook <- TRUE
  class(out) <- c("sd_influence", class(out))
  out
}
