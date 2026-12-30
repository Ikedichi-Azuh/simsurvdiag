## Recurrent events: residuals per gap and simulation from the fitted model.
##
## Data are in counting-process form, one row per interval (start, stop] with
## an event indicator, rows of the same subject on the calendar timescale
## (stpm2(..., recurrent = TRUE)), optionally with a frailty shared by the
## subject's rows (cluster = subject).
##
## Residual of each row: the predictive probability of an event in the row
## given the subject's history before it,
##   F = 1 - E[exp(-Z dH) | N_prev events, A_prev cumulative hazard],
## where dH is the conditional (frailty 1) cumulative hazard over the row and
## the expectation is over the posterior of the frailty Z given the history.
## Censored rows are randomized as usual. By the sequential probability
## integral transform these residuals are independent and uniform under the
## model, so the tests for single-event data apply unchanged.

is_recurrent <- function(fit, idv, resp) {
  (methods::is(fit, "stpm2") && isTRUE(fit@args$recurrent)) ||
    any(tapply(resp$status, idv, sum) > 1)
}

## Subject identifier for recurrent data: `id` if given, else the frailty
## cluster, else each row on its own.
recurrent_subject <- function(fit, id, dat, n) {
  if (!is.null(id)) {
    if (is.character(id) && length(id) == 1) return(dat[[id]])
    return(id)
  }
  fp <- frailty_par(fit)
  if (!is.null(fp)) return(fp$cluster)
  seq_len(n)
}

## Predictive survival E[exp(-e^b dH) | history] for a LogN frailty
## (b ~ N(0, theta)) given Nprev events and conditional cumulative hazard
## Aprev before the row. Adaptive Gauss-Hermite: nodes are centred at the
## posterior mode of b and scaled by its curvature, so the integral stays
## accurate when many past events make the posterior narrow.
logn_predictive <- function(Nprev, Aprev, dH, theta, K = 20) {
  b <- rep(0, length(Nprev))
  for (it in 1:50) {
    g <- -b / theta + Nprev - Aprev * exp(b)
    h <- -1 / theta - Aprev * exp(b)
    step <- g / h
    b <- b - step
    if (max(abs(step)) < 1e-10) break
  }
  sdv <- 1 / sqrt(1 / theta + Aprev * exp(b))
  gh <- gauss_hermite(K)
  B <- b + sqrt(2) * outer(sdv, gh$x)
  lp <- -B^2 / (2 * theta) + Nprev * B - Aprev * exp(B)
  lw <- sweep(lp, 2, log(gh$w) + gh$x^2, "+")
  m <- apply(lw, 1, max)
  w <- exp(lw - m)
  pmin(pmax(rowSums(w * exp(-dH * exp(B))) / rowSums(w), 1e-300), 1)
}

## Per-row residual quantities for recurrent data.
recurrent_core <- function(fit, dat, resp, subj) {
  H1 <- sd_predict(fit, dat, times = resp$time, type = "cumhaz")
  H0 <- ifelse(resp$t0 > 0, sd_predict(fit, dat, times = resp$t0, type = "cumhaz"), 0)
  dH <- pmax(H1 - H0, 0)
  rs <- row_order(subj, resp)
  ord <- rs$ord
  s <- rs$sidx[ord]
  excl <- function(x) { cx <- stats::ave(x[ord], s, FUN = cumsum); out <- numeric(length(x)); out[ord] <- cx - x[ord]; out }
  Nprev <- excl(resp$status)
  Aprev <- excl(dH)
  fp <- frailty_par(fit)
  S <- if (is.null(fp)) exp(-dH) else switch(fp$dist,
    Gamma = { a <- 1 / fp$theta + Nprev; b <- 1 / fp$theta + Aprev; exp(-a * log1p(dH / b)) },
    LogN = logn_predictive(Nprev, Aprev, dH, fp$theta))
  S <- pmin(pmax(S, 1e-300), 1)
  cs <- -log(S)
  mart <- resp$status - cs
  dev <- sign(mart) * sqrt(-2 * (mart + ifelse(resp$status == 1, log(pmax(resp$status - mart, 1e-300)), 0)))
  tmed <- stats::median(resp$time[resp$status == 1])
  Hm <- sd_predict(fit, dat, times = rep(tmed, nrow(dat)), type = "cumhaz")
  list(Fc = 1 - S, cs = cs, mart = mart, dev = dev, risk = log(pmax(Hm, 1e-300)),
       Nprev = Nprev, Aprev = Aprev, dH = dH)
}

## Simulate one recurrent-event data set from the fitted model. Each subject
## keeps its observed follow-up (first start to last stop) and covariate path;
## a frailty is drawn per cluster and events are generated in calendar time
## by inverting the conditional cumulative hazard. Rows are split at the
## simulated events, and at original row boundaries only where the model's
## covariates change.
simulate_recurrent <- function(fit, dat, resp, subj, grid) {
  rs <- row_order(subj, resp)
  ord <- rs$ord
  n <- length(ord)
  fp <- frailty_par(fit)
  z_row <- rep(1, nrow(dat))
  if (!is.null(fp)) {
    cl <- factor(fp$cluster)
    zk <- switch(fp$dist,
                 Gamma = stats::rgamma(nlevels(cl), shape = 1 / fp$theta, rate = 1 / fp$theta),
                 LogN = exp(stats::rnorm(nlevels(cl), 0, sqrt(fp$theta))))
    z_row <- zk[as.integer(cl)]
  }
  ## rows in subject/time order; frailty-scaled hazard over each row
  r_o <- ord
  s_o <- rs$sidx[ord]
  H0 <- grid_H(grid, r_o, resp$t0[r_o])
  H1 <- grid_H(grid, r_o, resp$time[r_o])
  dz <- pmax(z_row[r_o] * (H1 - H0), 0)
  cum <- cumsum(dz)                         # global, subjects concatenated
  last <- !duplicated(s_o, fromLast = TRUE)
  firstr <- !duplicated(s_o)
  lo_s <- (cum - dz)[firstr]                # each subject's start on the global scale
  hi_s <- cum[last]
  ## events: unit-rate Poisson process on each subject's [lo, hi]
  nev <- stats::rpois(length(hi_s), hi_s - lo_s)
  pos <- lo_s[rep(seq_along(nev), nev)] + stats::runif(sum(nev)) * rep(hi_s - lo_s, nev)
  pos <- sort(pos)
  ## row containing each event and the time inside it
  j <- findInterval(pos, c(0, cum), left.open = TRUE)
  j <- pmin(pmax(j, 1), n)
  r_ev <- r_o[j]
  target <- H0[j] + (pos - (cum[j] - dz[j])) / z_row[r_ev]
  te <- if (length(r_ev)) exp(invert_rows(grid$logH[grid_rows(grid, r_ev), , drop = FALSE], grid$lg,
                                           log(pmax(target, 1e-300)))) else numeric(0)
  te <- pmin(pmax(te, resp$t0[r_ev]), resp$time[r_ev])
  ## segments: each ordered row split at its events
  k <- tabulate(j, nbins = n)
  seg_row <- rep(seq_len(n), k + 1)          # index into ordered rows
  ev_split <- split(te, factor(j, levels = seq_len(n)))
  cuts <- unlist(lapply(seq_len(n), function(i) c(resp$t0[r_o[i]], ev_split[[i]])), use.names = FALSE)
  ends <- unlist(lapply(seq_len(n), function(i) c(ev_split[[i]], resp$time[r_o[i]])), use.names = FALSE)
  if (sum(k) == 0) { cuts <- resp$t0[r_o]; ends <- resp$time[r_o] }
  evs <- unlist(lapply(k, function(m) c(rep(1L, m), 0L)), use.names = FALSE)
  src <- r_o[seg_row]
  ## merge a censored segment with the next one of the same subject when
  ## contiguous with unchanged covariates
  key <- covariate_key(fit, dat)
  m <- length(src)
  same <- c(FALSE, evs[-m] == 0L & rs$sidx[src[-1]] == rs$sidx[src[-m]] & key[src[-1]] == key[src[-m]] &
              abs(cuts[-1] - ends[-m]) < 1e-10)
  g <- cumsum(!same)
  st <- cuts[!same]
  en <- ends[!duplicated(g, fromLast = TRUE)]
  ev <- evs[!duplicated(g, fromLast = TRUE)]
  src <- src[!same]
  d <- dat[src, , drop = FALSE]
  attr(d, "sd_rows") <- src
  rownames(d) <- NULL
  list(data = d, response = data.frame(t0 = st, time = en, status = ev), subj = subj[src])
}

## Observed against expected mean cumulative number of events over time.
## Expected: the risk-set average of the model's marginal rate.
plot_mcf <- function(res, npts = 100, level = 0.95, ...) {
  resp <- res$row_response
  fit <- res$fit
  dat <- res$data
  obs <- mcf_band(resp, res$subject, level)
  fp <- frailty_par(fit)
  mz <- if (is.null(fp)) 1 else if (fp$dist == "Gamma") 1 else exp(fp$theta / 2)
  tt <- seq(0, max(resp$time), length.out = npts + 1)
  Hgrid <- vapply(tt[-1], function(t) sd_predict(fit, dat, times = rep(t, nrow(dat)), type = "cumhaz"),
                  numeric(nrow(dat)))
  Hgrid <- cbind(0, Hgrid)
  inc <- vapply(seq_len(npts), function(j) {
    a <- tt[j]; b <- tt[j + 1]
    at <- resp$t0 < b & resp$time > a
    if (!any(at)) return(0)
    mz * mean(Hgrid[at, j + 1] - Hgrid[at, j])
  }, numeric(1))
  ex <- c(0, cumsum(inc))
  yl <- range(c(0, obs$mcf, ex, if (!is.null(obs$hi)) obs$hi[is.finite(obs$hi)]))
  graphics::plot(c(0, obs$time), c(0, obs$mcf), type = "n", ylim = yl,
                 xlab = "Time", ylab = "Mean cumulative number of events",
                 main = "Events over time: observed vs model", ...)
  if (!is.null(obs$lo)) {
    tt2 <- c(0, obs$time)
    xs <- rep(tt2, each = 2)[-1]
    lo <- rep(c(0, obs$lo), each = 2)[-(2 * length(tt2))]
    hi <- rep(c(0, obs$hi), each = 2)[-(2 * length(tt2))]
    graphics::polygon(c(xs, rev(xs)), c(lo, rev(hi)), col = grDevices::adjustcolor("grey60", 0.35), border = NA)
  }
  graphics::lines(c(0, obs$time), c(0, obs$mcf), type = "s")
  graphics::lines(tt, ex, col = "#1f6fb4", lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lty = c(1, NA, 1), lwd = c(1, NA, 2), pch = c(NA, 15, NA),
                   pt.cex = 1.8, col = c("black", grDevices::adjustcolor("grey60", 0.35), "#1f6fb4"),
                   legend = c("Observed (Nelson-Aalen)", sprintf("%.0f%% band (robust, per subject)", 100 * level), "Model"))
  invisible(list(observed = obs, expected = data.frame(time = tt, expected = ex)))
}

## Observed mean cumulative function (Nelson-Aalen) with the Lawless-Nadeau
## (1995) robust variance, which treats subjects as independent and allows
## any dependence between one subject's events, frailty included. The band
## is pointwise and log-transformed.
mcf_band <- function(resp, subj, level = 0.95) {
  ut <- sort(unique(resp$time[resp$status == 1]))
  J <- length(ut)
  if (!J) return(list(time = 0, mcf = 0))
  g <- match(subj, unique(subj)); G <- max(g)
  lo <- findInterval(resp$t0, ut) + 1L
  hi <- findInterval(resp$time, ut)
  keep <- hi >= lo
  Y <- tabulate(unlist(Map(seq.int, lo[keep], hi[keep])), J)
  d <- tabulate(match(resp$time[resp$status == 1], ut), J)
  dmu <- d / pmax(Y, 1)
  mcf <- cumsum(dmu)
  out <- list(time = ut, mcf = mcf)
  if (as.numeric(G) * J > 5e7) return(out)
  ## per subject: S_i(t) = sum over event times <= t of
  ##   (dN_i - Y_i * dmu) / Y, built with difference arrays over row ranges
  D <- matrix(0, G, J + 1)
  w <- dmu / pmax(Y, 1)
  rr <- which(keep)
  for (k in rr) { D[g[k], lo[k]] <- D[g[k], lo[k]] + 1; D[g[k], hi[k] + 1] <- D[g[k], hi[k] + 1] - 1 }
  Yi <- t(apply(D[, seq_len(J), drop = FALSE], 1, cumsum))
  if (G == 1) Yi <- matrix(Yi, 1)
  E <- matrix(0, G, J)
  ev <- which(resp$status == 1)
  ej <- match(resp$time[ev], ut)
  for (k in seq_along(ev)) E[g[ev[k]], ej[k]] <- E[g[ev[k]], ej[k]] + 1 / max(Y[ej[k]], 1)
  inc <- E - sweep(Yi, 2, w, "*")
  S <- t(apply(inc, 1, cumsum))
  if (G == 1) S <- matrix(S, 1)
  se <- sqrt(colSums(S^2))
  z <- stats::qnorm(1 - (1 - level) / 2)
  out$lo <- ifelse(mcf > 0, mcf * exp(-z * se / pmax(mcf, 1e-12)), 0)
  out$hi <- ifelse(mcf > 0, mcf * exp(z * se / pmax(mcf, 1e-12)), 0)
  out
}

## Time since the subject's previous event (or since its first entry when
## there is none) at the start of each row, and the number of previous events.
event_history <- function(res) {
  resp <- res$row_response
  rs <- row_order(res$subject, resp)
  ord <- rs$ord
  s <- rs$sidx[ord]
  ev_time <- ifelse(resp$status[ord] == 1, resp$time[ord], NA_real_)
  entry <- stats::ave(resp$t0[ord], s, FUN = min)
  ## last event time strictly before each row (carry forward within subject)
  prev <- stats::ave(ev_time, s, FUN = function(v) {
    out <- c(NA, v[-length(v)])
    for (i in seq_along(out)[-1]) if (is.na(out[i])) out[i] <- out[i - 1]
    out
  })
  ## overlapping or unsorted rows can put a previous event after a row's
  ## start; such rows count as starting at the event
  since <- pmax(resp$t0[ord] - ifelse(is.na(prev), entry, prev), 0)
  nprev <- stats::ave(resp$status[ord], s, FUN = function(v) cumsum(v) - v)
  out <- data.frame(since = numeric(length(ord)), nprev = numeric(length(ord)), first = logical(length(ord)))
  out$since[ord] <- since
  out$nprev[ord] <- nprev
  out$first[ord] <- is.na(prev)
  out
}

#' Check for event dependence in recurrent-event fits
#'
#' Events often cluster in time: risk is raised for a while after an event.
#' A frailty only captures that some subjects have more events overall, not
#' this short-term clustering. This check relates the normal-scale residuals
#' of each interval to the time since the subject's previous event and to the
#' number of previous events, with quantile-regression trend tests (spline
#' in log time since the last event). Under the model there is no relation.
#' `plot()` shows residuals against both, with the same simultaneous bands as
#' the residuals-vs-fitted plot. A trend against the time since the last
#' event points to event dependence; adding that time (for example
#' `log1p(since)`) as a covariate usually fixes it. A trend against the
#' number of previous events means busy subjects are predicted badly, which
#' points to a frailty variance or distribution that does not match the data.
#'
#' @inheritParams test_uniformity
#' @examples
#' library(rstpm2)
#' d <- sim_recurrent(60, seed = 1)
#' fit <- stpm2(Surv(start, stop, event) ~ age + trt, data = d, df = 3,
#'              cluster = d$id, RandDist = "Gamma", recurrent = TRUE)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' ed <- check_event_dependence(res)
#' ed
#' plot(ed)
#' @export
check_event_dependence <- function(res) {
  stopifnot(inherits(res, "survres"))
  if (!isTRUE(res$recurrent)) stop("check_event_dependence() is for recurrent-event fits.", call. = FALSE)
  h <- event_history(res)
  x1 <- log1p(h$since)
  x2 <- h$nprev
  p_trend <- function(x) {
    ok <- is.finite(x)
    if (!requireNamespace("quantreg", quietly = TRUE) || length(unique(x[ok])) < 3) return(NA_real_)
    x <- x[ok]
    B <- if (length(unique(x)) > 5) suppressWarnings(splines::ns(x, df = 3)) else as.matrix(x)
    pq <- vapply(seq_len(min(ncol(res$r), 5)), function(j) {
      y <- res$r[ok, j]
      f1 <- tryCatch(suppressWarnings(quantreg::rq(y ~ B, tau = 0.5)), error = function(e) NULL)
      if (is.null(f1)) return(NA_real_)
      ## joint Wald test of the spline coefficients (nid standard errors)
      sm <- tryCatch(suppressWarnings(summary(f1, se = "nid", covariance = TRUE)), error = function(e) NULL)
      if (is.null(sm) || is.null(sm$cov)) return(NA_real_)
      b <- stats::coef(f1)[-1]; V <- sm$cov[-1, -1, drop = FALSE]
      w <- tryCatch(drop(t(b) %*% solve(V, b)), error = function(e) NA_real_)
      stats::pchisq(w, length(b), lower.tail = FALSE)
    }, numeric(1))
    cauchy_combine(pq[is.finite(pq)])
  }
  split_at_events <- length(unique(round(x1[!h$first & is.finite(x1)], 8))) <= 2
  tab <- data.frame(test = c("Median trend vs log(1 + time since last event)", "Median trend vs number of previous events"),
                    p.value = c(if (split_at_events) NA_real_ else p_trend(x1), p_trend(x2)))
  ## mean residual right after an event versus otherwise
  short <- !h$first & h$since <= stats::quantile(h$since[!h$first], 0.1)
  note <- if (split_at_events) {
    "Rows run from event to event, so every interval starts at a previous event; time since the last event is then the interval itself and only the number of previous events is tested."
  } else sprintf("Mean residual in the 10%% of intervals closest to a previous event: %.2f (overall %.2f).",
                 mean(res$r[short, 1]), mean(res$r[, 1]))
  out <- new_sd_test("Event dependence (recurrent events)", tab, cauchy_combine(tab$p.value[is.finite(tab$p.value)]),
                     details = list(note = note), extra = h)
  out$res <- res
  class(out) <- c("sd_eventdep", class(out))
  out
}

#' @export
plot.sd_eventdep <- function(x, ...) {
  h <- x$extra
  both <- length(unique(round(h$since[!h$first], 8))) > 2
  ## one panel when time since the last event cannot be tested
  op <- graphics::par(mfrow = c(1, if (both) 2 else 1), mar = c(4, 4, 2.5, 1))
  on.exit(graphics::par(op))
  if (both)
    plot_resid_vs(x$res, covariate = log1p(h$since), xlab = "log(1 + time since previous event)", ...)
  plot_resid_vs(x$res, covariate = h$nprev, xlab = "Number of previous events", ...)
  invisible(x)
}
