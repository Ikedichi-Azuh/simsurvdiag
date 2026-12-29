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

## Gauss-Hermite posterior expectation for a LogN frailty: rows x nodes.
logn_predictive <- function(Nprev, Aprev, dH, theta, K = 30) {
  gh <- gauss_hermite(K)
  b <- sqrt(2 * theta) * gh$x
  eb <- exp(b)
  lw <- outer(Nprev, b) - outer(Aprev, eb)
  lw <- sweep(lw, 2, log(gh$w), "+")
  m <- apply(lw, 1, max)
  w <- exp(lw - m)
  num <- rowSums(w * exp(-outer(dH, eb)))
  pmin(pmax(num / rowSums(w), 1e-300), 1)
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
  fp <- frailty_par(fit)
  z_row <- rep(1, nrow(dat))
  if (!is.null(fp)) {
    cl <- factor(fp$cluster)
    zk <- switch(fp$dist,
                 Gamma = stats::rgamma(nlevels(cl), shape = 1 / fp$theta, rate = 1 / fp$theta),
                 LogN = exp(stats::rnorm(nlevels(cl), 0, sqrt(fp$theta))))
    z_row <- zk[as.integer(cl)]
  }
  vars <- intersect(model_vars(fit, dat), names(dat))
  key <- if (length(vars)) do.call(paste, c(lapply(dat[vars], as.character), sep = "\r")) else rep("", nrow(dat))
  Hr <- function(r, t) grid_H(grid, r, t)
  inv <- function(r, h) exp(invert_rows(grid$logH[r, , drop = FALSE], grid$lg, log(h)))
  src <- integer(0); st <- numeric(0); en <- numeric(0); ev <- integer(0)
  for (k in seq_len(rs$ns)) {
    rows <- rs$ord[rs$sidx[rs$ord] == k]
    E <- stats::rexp(1)
    for (r in rows) {
      cur <- resp$t0[r]; stop_r <- resp$time[r]; z <- z_row[r]
      Hend <- Hr(r, stop_r)
      repeat {
        Hcur <- Hr(r, cur)
        if (Hcur + E / z < Hend) {
          te <- min(max(inv(r, Hcur + E / z), cur + 1e-8), stop_r)
          src <- c(src, r); st <- c(st, cur); en <- c(en, te); ev <- c(ev, 1L)
          cur <- te; E <- stats::rexp(1)
        } else {
          E <- E - z * (Hend - Hcur)
          src <- c(src, r); st <- c(st, cur); en <- c(en, stop_r); ev <- c(ev, 0L)
          break
        }
      }
    }
  }
  ## merge a segment into the previous kept one of the same subject when that
  ## one is censored, contiguous and has the same covariates
  n <- length(src)
  keep <- rep(TRUE, n)
  j <- 1L
  if (n > 1) for (i in 2:n) {
    if (ev[j] == 0L && rs$sidx[src[j]] == rs$sidx[src[i]] && key[src[j]] == key[src[i]] &&
        abs(en[j] - st[i]) < 1e-10) {
      en[j] <- en[i]; ev[j] <- ev[i]; keep[i] <- FALSE
    } else j <- i
  }
  src <- src[keep]; st <- st[keep]; en <- en[keep]; ev <- ev[keep]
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
