#' Simulate residuals for a fitted survival model
#'
#' Computes randomized survival probability residuals (the censored-data form
#' of the Dunn-Smyth randomized quantile residual) and, optionally, data sets
#' simulated from the fitted model for simulation-calibrated tests.
#'
#' For subject \eqn{i} with entry time \eqn{t_{0i}}, observed time \eqn{t_i}
#' and event indicator \eqn{d_i}, let \eqn{F_i = 1 - S(t_i)/S(t_{0i})}. Events
#' get \eqn{u_i = F_i}; censored subjects get
#' \eqn{u_i = F_i + V_i (1 - F_i)} with \eqn{V_i \sim U(0, 1)}. Under a correct
#' model with independent censoring, \eqn{u_i \sim U(0, 1)}. Because censored
#' residuals are random, they are drawn `nrand` times and every test combines
#' its p-values over draws with the Cauchy combination rule.
#'
#' For frailty fits the marginal (frailty-integrated) survival is used, so the
#' residuals are marginally uniform; within-cluster dependence is assessed by
#' the dependence diagnostics.
#'
#' @param fit A fitted model with [adapters] methods (currently `stpm2` and
#'   `pstpm2` from rstpm2).
#' @param nrand Number of randomizations of the censored residuals.
#' @param nsim Number of data sets simulated from the fitted model. Needed for
#'   `refit = TRUE` and for simulation envelopes; 0 skips simulation.
#' @param refit If `TRUE`, refit the model to every simulated data set and
#'   store its residuals. Tests then use these as their null distribution
#'   (parametric bootstrap), which removes the conservativeness caused by
#'   estimated parameters.
#' @param censoring How simulated data are censored: `"km"` draws censoring
#'   times from the reverse Kaplan-Meier estimate of the censoring
#'   distribution; `"none"` leaves simulated times uncensored.
#' @param parallel Run the refits in parallel (needs the future.apply
#'   package). `TRUE` uses all cores but one, a number sets the number of
#'   workers. If you have set a `future::plan()` yourself it is used as is.
#'   Each worker holds its own copy of the data and model, so with large
#'   data sets choose fewer workers than cores if memory is short.
#' @param id Subject identifier for counting-process data (several rows per
#'   subject, as with time-varying covariates in `Surv(start, stop, event)`):
#'   a vector or the name of a column of the fitting data. Residuals are then
#'   computed per subject by summing cumulative hazard over the subject's
#'   rows, and simulation follows each subject's observed covariate path,
#'   carrying the last row forward after the end of follow-up.
#' @param interval For recurrent events: treat each event as known only to
#'   lie somewhere in its row, as with data recorded on a fixed grid (one row
#'   per hour, an event flagged for the hour). An event row's residual is
#'   then drawn uniformly between 0 and its predicted event probability,
#'   instead of being set to that probability, which would put every event
#'   at the end of its row and bend the Cox-Snell plot upwards for a correct
#'   model. `NULL` (default) switches it on when at least 90% of the rows
#'   have the same length.
#' @param seed Optional random seed.
#' @param progress Print the number of refits done and an estimated time
#'   left (sequential runs only).
#' @return An object of class `survres`.
#' @export
#' @examples
#' \donttest{
#' library(rstpm2)
#' fit <- stpm2(Surv(rectime, censrec == 1) ~ hormon, data = brcancer, df = 3)
#' res <- simulate_residuals(fit)
#' res
#' plot(res)
#' }
simulate_residuals <- function(fit, nrand = 20, nsim = 199, refit = TRUE, id = NULL,
                               censoring = c("km", "none"), parallel = FALSE,
                               interval = NULL, seed = NULL, progress = interactive()) {
  censoring <- match.arg(censoring)
  if (!is.null(seed)) set.seed(seed)
  if (nsim < 1) refit <- FALSE
  resp <- sd_response(fit)
  dat <- sd_data(fit)
  if (methods::is(fit, "stpm2") && isTRUE(fit@args$recurrent) && is.null(id)) {
    subj <- recurrent_subject(fit, NULL, dat, nrow(resp))
    return(residuals_recurrent(fit, dat, resp, subj, nrand, nsim, refit, parallel, progress, interval))
  }
  idv <- resolve_id(id, dat, nrow(resp), resp)
  if (is_recurrent(fit, idv, resp))
    return(residuals_recurrent(fit, dat, resp, idv, nrand, nsim, refit, parallel, progress, interval))

  rows <- residual_core(fit, dat, resp)
  sub <- aggregate_subjects(rows, resp, idv)
  u <- randomize_u(sub$Fc, sub$response$status, nrand)

  sim <- NULL
  nfail <- 0L
  if (nsim > 0) {
    grid <- logH_grid(fit, dat, resp)
    Csub <- if (censoring == "km") {
      matrix(draw_censoring(sub$response, nrow(sub$response) * nsim,
                            t0 = rep(sub$response$t0, nsim)), ncol = nsim)
    } else matrix(Inf, nrow(sub$response), nsim)
    sims <- lapply(seq_len(nsim), function(s)
      simulate_paths(fit, dat, resp, idv, grid, Csub[, s]))
    sim <- list(time = vapply(sims, function(x) x$sub_time, numeric(nrow(sub$response))),
                status = vapply(sims, function(x) x$sub_status, numeric(nrow(sub$response))))
    if (refit) {
      one <- function(s) {
        x <- sims[[s]]
        nf <- sd_refit(fit, x$response, data = x$data)
        if (is.null(nf)) return(rep(NA_real_, nrow(sub$response)))
        core <- tryCatch(residual_core(nf, x$data, x$response), error = function(e) NULL)
        if (is.null(core)) return(rep(NA_real_, nrow(sub$response)))
        aggregate_subjects(core, x$response, x$id)$Fc
      }
      lst <- run_refits(seq_len(nsim), one, parallel, progress)
      Fsim <- do.call(cbind, lst)
      ok <- colSums(is.na(Fsim)) == 0
      nfail <- sum(!ok)
      if (nfail > 0) warning(nfail, " of ", nsim, " refits failed and were dropped.", call. = FALSE)
      sim$Fsim <- Fsim[, ok, drop = FALSE]
      sim$Fstatus <- sim$status[, ok, drop = FALSE]
    }
  }

  structure(list(
    fit = fit, data = dat, row_response = resp, id = idv,
    response = sub$response, first_row = sub$first_row,
    u = u, r = stats::qnorm(u),
    coxsnell = sub$cs, martingale = sub$mart, deviance = sub$dev,
    Fc = sub$Fc, risk = sub$risk,
    sim = sim, refit = refit, rseed = sample.int(.Machine$integer.max, 1),
    nrand = nrand, nsim = nsim, nfail = nfail, censoring = censoring
  ), class = "survres")
}

## Deterministic residual quantities shared by observed and refitted fits.
residual_core <- function(fit, dat, resp) {
  St <- sd_predict(fit, dat, times = resp$time, type = "surv", marginal = TRUE)
  S0 <- ifelse(resp$t0 > 0, sd_predict(fit, dat, times = resp$t0, type = "surv", marginal = TRUE), 1)
  Sc <- pmin(pmax(St / S0, 1e-300), 1)
  cs <- -log(Sc)
  mart <- resp$status - cs
  dev <- sign(mart) * sqrt(-2 * (mart + ifelse(resp$status == 1, log(pmax(resp$status - mart, 1e-300)), 0)))
  tmed <- stats::median(resp$time[resp$status == 1])
  if (!is.finite(tmed)) tmed <- stats::median(resp$time)
  Hm <- sd_predict(fit, dat, times = rep(tmed, nrow(dat)), type = "cumhaz")
  list(Fc = 1 - Sc, cs = cs, mart = mart, dev = dev, risk = log(pmax(Hm, 1e-300)))
}

randomize_u <- function(Fc, status, nrand, interval = FALSE) {
  n <- length(Fc)
  u <- matrix(Fc, n, nrand)
  ev <- status == 1
  if (interval && any(ev))
    u[ev, ] <- Fc[ev] * matrix(stats::runif(sum(ev) * nrand), sum(ev), nrand)
  cens <- status == 0
  if (any(cens)) {
    v <- matrix(stats::runif(sum(cens) * nrand), sum(cens), nrand)
    u[cens, ] <- Fc[cens] + v * (1 - Fc[cens])
  }
  pmin(pmax(u, 1e-12), 1 - 1e-12)
}

## Draw censoring times from the reverse Kaplan-Meier estimate, conditional on
## exceeding t0. Mass beyond the last observed time goes to the largest
## follow-up time (administrative end of study).
draw_censoring <- function(resp, m, t0 = 0) {
  km <- survival::survfit(survival::Surv(resp$time, 1 - resp$status) ~ 1)
  tt <- km$time
  G <- km$surv
  tmax <- max(resp$time)
  t0 <- rep_len(t0, m)
  G0 <- ifelse(t0 > 0, stats::stepfun(tt, c(1, G))(t0), 1)
  target <- stats::runif(m) * G0
  ## smallest t with G(t) <= target
  j <- findInterval(-target, -G, left.open = TRUE) + 1L
  j[j > length(G)] <- NA_integer_
  out <- ifelse(is.na(j), tmax, tt[pmax(j, 1)])
  pmax(out, t0 + 1e-8)
}

#' @export
print.survres <- function(x, ...) {
  resp <- x$response
  cat("Simulated residuals for a", class(x$fit)[1], "fit\n")
  if (isTRUE(x$recurrent)) {
    cat(sprintf("  Recurrent events: %d subjects, %d intervals, %d events\n", length(unique(x$subject)),
                nrow(resp), sum(resp$status)))
    if (isTRUE(x$interval))
      cat("  Rows on a fixed grid: each event is placed at random within its row\n")
  } else cat(sprintf("  %d subjects, %d events (%.0f%% censored)\n", nrow(resp), sum(resp$status),
              100 * mean(resp$status == 0)))
  cat(sprintf("  %d randomizations of censored residuals\n", x$nrand))
  if (x$nsim > 0)
    cat(sprintf("  %d simulated data sets (%s censoring)%s\n", x$nsim, x$censoring,
                if (x$refit) sprintf(", refitted (%d failed)", x$nfail) else ""))
  cat("Use plot() for residual plots and diagnose() or test_*() for tests.\n")
  invisible(x)
}

#' Extract residuals from a survres object
#'
#' @param object A `survres` object.
#' @param type Residual type. `"uniform"` and `"normal"` return the first
#'   randomization unless `all = TRUE`.
#' @param all Return all randomizations as a matrix.
#' @param ... Unused.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' head(residuals(res, type = "normal"))
#' head(residuals(res, type = "martingale"))
#' @export
residuals.survres <- function(object, type = c("uniform", "normal", "coxsnell", "martingale", "deviance"),
                              all = FALSE, ...) {
  type <- match.arg(type)
  switch(type,
         uniform = if (all) object$u else object$u[, 1],
         normal = if (all) object$r else object$r[, 1],
         coxsnell = object$coxsnell,
         martingale = object$martingale,
         deviance = object$deviance)
}

## Cauchy combination of possibly dependent p-values (Liu and Xie 2020).
cauchy_combine <- function(p) {
  p <- p[is.finite(p)]
  if (!length(p)) return(NA_real_)
  p <- pmin(pmax(p, 1e-15), 0.999)
  t <- mean(tan((0.5 - p) * pi))
  0.5 - atan(t) / pi
}

## lapply that silences the console chatter of failing refits
quiet_lapply <- function(X, FUN) {
  op <- options(try.outFile = nullfile())
  on.exit(options(op))
  utils::capture.output(out <- suppressMessages(lapply(X, FUN)), type = "output")
  out
}

## Wrap FUN so that each call reports progress on stderr (stdout is
## captured to silence the model fitting functions).
with_progress <- function(FUN, n, show, what = "Refitting simulated data") {
  if (!isTRUE(show)) return(FUN)
  start <- Sys.time()
  force(n)
  function(i, ...) {
    out <- FUN(i, ...)
    el <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    left <- el / i * (n - i)
    fmt <- function(s) if (s >= 3600) sprintf("%.1f h", s / 3600) else if (s >= 60) sprintf("%.0f min", s / 60) else sprintf("%.0f s", s)
    cat(sprintf("\r%s: %d of %d done, about %s left   ", what, i, n, fmt(left)),
        file = stderr())
    if (i == n) cat(sprintf("\r%s: %d of %d done in %s.            \n", what, n, n, fmt(el)),
                    file = stderr())
    out
  }
}

## Evaluate expr with a fixed seed, restoring the caller's RNG state.
with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv())
  })
  set.seed(seed)
  expr
}

has_refit_null <- function(res) {
  (!is.null(res$sim$Fsim) && ncol(res$sim$Fsim) > 0) || length(res$sim$Flist) > 0
}
n_refit_null <- function(res) if (length(res$sim$Flist)) length(res$sim$Flist) else ncol(res$sim$Fsim)

## Null distribution of a randomization-averaged statistic from refitted
## simulations: for each simulated data set, randomize its residuals `nrand`
## times exactly as for the observed data and average f() over draws.
## f returns a numeric vector; result is nsim x length(f()).
null_avg_stat <- function(res, f) {
  L <- res$sim$Flist
  if (is.null(L)) L <- lapply(seq_len(ncol(res$sim$Fsim)), function(s)
    list(F = res$sim$Fsim[, s], status = res$sim$Fstatus[, s]))
  with_seed(res$rseed, {
    out <- lapply(L, function(x) {
      u <- randomize_u(x$F, x$status, res$nrand)
      rowMeans(matrix(apply(u, 2, f), ncol = res$nrand))
    })
  })
  do.call(rbind, out)
}

## Observed randomization-averaged statistic
obs_avg_stat <- function(res, f) rowMeans(matrix(apply(res$u, 2, f), ncol = res$nrand))

## Recurrent-event version of simulate_residuals(): one residual per row
## (gap), simulations of whole event histories, refitted.
residuals_recurrent <- function(fit, dat, resp, subj, nrand, nsim, refit, parallel, progress = FALSE,
                                interval = NULL) {
  core <- recurrent_core(fit, dat, resp, subj)
  if (is.null(interval)) interval <- on_fixed_grid(resp)
  u <- randomize_u(core$Fc, resp$status, nrand, interval = interval)
  if (interval) {
    ev <- resp$status == 1
    core$cs[ev] <- -log1p(-u[ev, 1])
  }
  sim <- NULL
  nfail <- 0L
  refit <- refit && nsim > 0
  if (refit) {
    grid <- logH_grid(fit, dat, resp)
    one <- function(s) {
      x <- simulate_recurrent(fit, dat, resp, subj, grid)
      nf <- sd_refit(fit, x$response, data = x$data)
      if (is.null(nf)) return(NULL)
      cc <- tryCatch(recurrent_core(nf, x$data, x$response, x$subj), error = function(e) NULL)
      if (is.null(cc) || any(!is.finite(cc$Fc))) return(NULL)
      list(F = cc$Fc, status = x$response$status)
    }
    lst <- run_refits(seq_len(nsim), one, parallel, progress)
    ok <- !vapply(lst, is.null, logical(1))
    nfail <- sum(!ok)
    if (nfail > 0) warning(nfail, " of ", nsim, " refits failed and were dropped.", call. = FALSE)
    sim <- list(Flist = lst[ok])
  }
  n <- nrow(resp)
  structure(list(
    fit = fit, data = dat, row_response = resp, id = seq_len(n), subject = subj,
    response = resp, first_row = seq_len(n),
    u = u, r = stats::qnorm(u),
    coxsnell = core$cs, martingale = core$mart, deviance = core$dev,
    Fc = core$Fc, risk = core$risk,
    sim = sim, refit = refit, rseed = sample.int(.Machine$integer.max, 1),
    nrand = nrand, nsim = if (refit) nsim else 0L, nfail = nfail, censoring = "observed follow-up",
    recurrent = TRUE, interval = interval
  ), class = "survres")
}

## TRUE when the rows look like a fixed recording grid (e.g. one row per hour)
on_fixed_grid <- function(resp) {
  len <- signif(resp$time - resp$t0, 6)
  length(len) > 20 && max(table(len)) >= 0.9 * length(len)
}

## Run refits sequentially (with progress) or in parallel with future.apply.
## parallel = TRUE uses all cores but one; a number sets the workers. A plan
## the user has set is respected; otherwise a multisession plan is set for
## the call and restored afterwards.
run_refits <- function(X, FUN, parallel = FALSE, progress = FALSE, what = "Refitting simulated data") {
  n <- length(X)
  use_par <- !isFALSE(parallel) && !identical(parallel, 0) && n > 1 &&
    requireNamespace("future.apply", quietly = TRUE) && requireNamespace("future", quietly = TRUE)
  if (!use_par) {
    if (!isFALSE(parallel) && !requireNamespace("future.apply", quietly = TRUE))
      message("Install the future.apply package to run refits in parallel; running them one at a time.")
    return(quiet_lapply(seq_len(n), with_progress(function(i) FUN(X[[i]]), n, progress, what)))
  }
  if (inherits(future::plan(), "sequential")) {
    w <- if (is.numeric(parallel)) as.integer(parallel) else max(1L, future::availableCores() - 1L)
    w <- min(w, n)
    oplan <- future::plan(future::multisession, workers = w)
    on.exit(future::plan(oplan), add = TRUE)
  } else w <- future::nbrOfWorkers()
  if (isTRUE(progress)) message(sprintf("%s: %d refits on %d workers...", what, n, w))
  t0 <- Sys.time()
  out <- future.apply::future_lapply(X, FUN, future.seed = TRUE)
  if (isTRUE(progress)) message(sprintf("%s: done in %s.", what, format(round(Sys.time() - t0))))
  out
}
