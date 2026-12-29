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
plot_mcf <- function(res, npts = 100, ...) {
  resp <- res$row_response
  fit <- res$fit
  dat <- res$data
  sf <- survival::survfit(survival::Surv(resp$t0, resp$time, resp$status) ~ 1)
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
  graphics::plot(sf$time, sf$cumhaz, type = "s", ylim = range(c(0, sf$cumhaz, ex)),
                 xlab = "Time", ylab = "Mean cumulative number of events",
                 main = "Events over time: observed vs model", ...)
  graphics::lines(tt, ex, col = "#1f6fb4", lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lty = 1, lwd = c(1, 2), col = c("black", "#1f6fb4"),
                   legend = c("Observed (Nelson-Aalen)", "Model"))
  invisible(data.frame(time = tt, expected = ex))
}
