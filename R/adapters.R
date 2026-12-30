#' Model adapter generics
#'
#' simsurvdiag reads a fitted model through these generics. Methods exist for
#' `stpm2`/`pstpm2` (rstpm2), `flexsurvreg` (flexsurv, including
#' `flexsurvspline()` fits) and `coxph` (survival). To add a new model class,
#' write one method for each.
#'
#' * `sd_response()` returns a data frame with columns `t0` (entry time, 0
#'   when there is no delayed entry), `time` and `status` (1 = event), one row
#'   per subject used in the fit.
#' * `sd_predict()` returns survival, cumulative hazard or hazard for each row
#'   of `newdata` at the matching element of `times`.
#' * `sd_simulate()` draws event times from the fitted model.
#' * `sd_refit()` refits the same model to new responses. Methods may take a
#'   `data` argument: covariate rows matching `response`, for simulated
#'   counting-process data whose rows differ from the fit's.
#'
#' @param fit A fitted survival model.
#' @param newdata Data frame of covariates; defaults to the fitting data.
#' @param times Times at which to predict, recycled to `nrow(newdata)`.
#' @param type One of `"surv"`, `"cumhaz"`, `"hazard"`.
#' @param marginal For frailty models, return the marginal (population
#'   averaged) quantity instead of the conditional one at frailty 1.
#' @param ... Passed to methods.
#' @name adapters
NULL

#' @rdname adapters
#' @export
sd_response <- function(fit, ...) UseMethod("sd_response")

#' @rdname adapters
#' @export
sd_predict <- function(fit, newdata = NULL, times, type = c("surv", "cumhaz", "hazard"),
                       marginal = FALSE, ...) UseMethod("sd_predict")

#' @rdname adapters
#' @param nsim Number of draws per row of `newdata`.
#' @param t0 Optional entry times: draws are conditional on survival to `t0`.
#' @return For `sd_simulate()`, an `nrow(newdata)` by `nsim` matrix of event
#'   times.
#' @export
sd_simulate <- function(fit, nsim = 1, newdata = NULL, t0 = NULL, ...) UseMethod("sd_simulate")

#' @rdname adapters
#' @param response Data frame with columns `t0`, `time`, `status`.
#' @export
sd_refit <- function(fit, response, ...) UseMethod("sd_refit")

#' @rdname adapters
#' @return For `sd_data()`, the data frame of subjects used in the fit.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(100, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' head(sd_response(fit))
#' sd_predict(fit, d[1:3, ], times = 2, type = "surv")
#' sd_simulate(fit, nsim = 2, newdata = d[1:3, ])
#' @export
sd_data <- function(fit, ...) UseMethod("sd_data")

## ---------------------------------------------------------------------------
## stpm2 / pstpm2 methods (S4 classes, dispatched through S3 on class name)
## ---------------------------------------------------------------------------

is_stpm2 <- function(fit) methods::is(fit, "stpm2") || methods::is(fit, "pstpm2")

stopifnot_stpm2 <- function(fit) {
  if (!is_stpm2(fit)) stop("`fit` must be an rstpm2 stpm2 or pstpm2 model.", call. = FALSE)
  if (isTRUE(fit@interval)) stop("Interval-censored fits are not supported yet.", call. = FALSE)
  if (!is.null(fit@args$bhazard) && any(fit@args$bhazard != 0))
    stop("Relative survival fits (bhazard) are not supported yet.", call. = FALSE)
  invisible(TRUE)
}

#' @export
sd_data.stpm2 <- function(fit, ...) {
  d <- fit@args$data
  if (is.null(d)) d <- fit@data
  as.data.frame(d)
}
#' @export
sd_data.pstpm2 <- sd_data.stpm2

#' @export
sd_response.stpm2 <- function(fit, ...) {
  stopifnot_stpm2(fit)
  d <- sd_data(fit)
  time <- as.numeric(fit@args$time)
  status <- as.numeric(fit@args$event)
  t0 <- if (isTRUE(fit@delayed)) as.numeric(eval(fit@time0Expr, d, parent.frame())) else rep(0, length(time))
  data.frame(t0 = t0, time = time, status = status)
}
#' @export
sd_response.pstpm2 <- sd_response.stpm2

#' @export
sd_predict.stpm2 <- function(fit, newdata = NULL, times, type = c("surv", "cumhaz", "hazard"),
                             marginal = FALSE, ...) {
  type <- match.arg(type)
  if (is.null(newdata)) newdata <- sd_data(fit)
  n <- nrow(newdata)
  times <- rep_len(times, n)
  out <- rep(NA_real_, n)
  pos <- times > 0
  if (type == "surv") out[!pos] <- 1
  if (type == "cumhaz") out[!pos] <- 0
  if (!any(pos)) return(out)
  nd <- newdata[pos, , drop = FALSE]
  nd[[fit@timeVar]] <- times[pos]
  ptype <- if (marginal && isTRUE(fit@frailty)) {
    switch(type, surv = "margsurv", cumhaz = "margsurv", hazard = "marghaz")
  } else type
  val <- as.numeric(rstpm2::predict(fit, newdata = nd, type = ptype))
  if (marginal && isTRUE(fit@frailty) && type == "cumhaz") val <- -log(val)
  out[pos] <- val
  out
}
#' @export
sd_predict.pstpm2 <- sd_predict.stpm2

## Frailty parameters of an stpm2 frailty fit: list(dist, theta)
frailty_par <- function(fit) {
  if (!is_stpm2(fit) || !isTRUE(fit@frailty)) return(NULL)
  cf <- fit@fullcoef
  lt <- cf[["logtheta"]]
  list(dist = fit@args$RandDist, theta = exp(lt), cluster = fit@args$cluster)
}

#' @export
sd_simulate.stpm2 <- function(fit, nsim = 1, newdata = NULL, t0 = NULL,
                              conditional_frailty = FALSE, grid_size = 200, ...) {
  stopifnot_stpm2(fit)
  sd_simulate.default(fit, nsim = nsim, newdata = newdata, t0 = t0,
                      conditional_frailty = conditional_frailty, grid_size = grid_size)
}

## Generic simulation by inverting each row's cumulative hazard, tabulated on
## a log-time grid with sd_predict().
#' @export
sd_simulate.default <- function(fit, nsim = 1, newdata = NULL, t0 = NULL,
                                conditional_frailty = FALSE, grid_size = 200, ...) {
  if (is.null(newdata)) newdata <- sd_data(fit)
  n <- nrow(newdata)
  if (is.null(t0)) t0 <- rep(0, n)
  t0 <- rep_len(t0, n)
  resp <- sd_response(fit)
  ## log-time grid spanning well beyond the data; outside the boundary knots
  ## the stpm2 natural spline is linear in log t, so linear extrapolation of
  ## log H on log t is exact there for the default spline basis.
  rng <- range(resp$time[resp$time > 0])
  lg <- seq(log(rng[1]) - 2, log(rng[2]) + 1, length.out = grid_size)
  idx <- rep(seq_len(n), each = grid_size)
  nd <- newdata[idx, , drop = FALSE]
  H <- sd_predict(fit, nd, times = exp(rep(lg, n)), type = "cumhaz")
  logH <- matrix(log(pmax(H, 1e-300)), nrow = n, byrow = TRUE)
  ## cumulative hazard at entry
  H0 <- ifelse(t0 > 0, sd_predict(fit, newdata, times = pmax(t0, 1e-12), type = "cumhaz"), 0)
  ## frailty draws per cluster (marginal simulation)
  fp <- frailty_par(fit)
  out <- matrix(NA_real_, n, nsim)
  for (s in seq_len(nsim)) {
    z <- rep(1, n)
    if (!is.null(fp) && !conditional_frailty) {
      cl <- factor(fp$cluster)
      k <- nlevels(cl)
      zk <- switch(fp$dist,
                   Gamma = stats::rgamma(k, shape = 1 / fp$theta, rate = 1 / fp$theta),
                   LogN = exp(stats::rnorm(k, 0, sqrt(fp$theta))))
      z <- zk[as.integer(cl)]
    }
    ## solve z * (H(T) - H(t0)) = -log U  =>  H(T) = H(t0) - log(U) / z
    target <- log(H0 - log(stats::runif(n)) / z)
    out[, s] <- exp(invert_rows(logH, lg, target))
  }
  out
}
#' @export
sd_simulate.pstpm2 <- sd_simulate.stpm2

## For each row i, find x with f_i(x) = target_i where f_i is tabulated on a
## common increasing grid `x` (values in row i of `fx`, assumed increasing).
## Linear interpolation inside, linear extrapolation using the end segments.
invert_rows <- function(fx, x, target) {
  n <- nrow(fx); g <- ncol(fx)
  res <- numeric(n)
  for (i in seq_len(n)) {
    f <- fx[i, ]
    ti <- target[i]
    j <- findInterval(ti, f)
    if (j < 1) j <- 1
    if (j >= g) j <- g - 1
    slope <- (f[j + 1] - f[j]) / (x[j + 1] - x[j])
    ## a flat end (e.g. a Cox baseline after its last event time) never
    ## reaches the target: place the time far beyond the grid
    res[i] <- if (is.finite(slope) && slope > 0) x[j] + (ti - f[j]) / slope else if (ti > f[g]) x[g] + 5 else x[1] - 5
  }
  res
}

#' @export
sd_refit.stpm2 <- function(fit, response, data = NULL, ...) {
  stopifnot_stpm2(fit)
  if (!is.name(fit@timeExpr))
    stop("Refitting needs the time in Surv() to be a plain variable name.", call. = FALSE)
  rows <- if (is.null(data)) seq_len(nrow(response)) else attr(data, "sd_rows")
  d <- if (is.null(data)) sd_data(fit) else data
  d[[fit@timeVar]] <- response$time
  d[[".sd_status"]] <- response$status
  cl <- fit@Call
  f <- stats::as.formula(fit@call.formula)
  env <- environment(f)
  if (is.null(env)) env <- globalenv()
  lhs <- if (isTRUE(fit@delayed)) {
    if (!is.name(fit@time0Expr))
      stop("Refitting needs the entry time in Surv() to be a plain variable name.", call. = FALSE)
    d[[as.character(fit@time0Expr)]] <- response$t0
    call("Surv", fit@time0Expr, fit@timeExpr, quote(.sd_status))
  } else call("Surv", fit@timeExpr, quote(.sd_status))
  f[[2]] <- lhs
  cl$formula <- f
  cl$data <- d
  if (!is.null(cl$subset)) cl$subset <- NULL
  if (isTRUE(fit@frailty)) {
    clus <- fit@args$oldcluster
    if (is.null(clus)) clus <- fit@args$cluster
    cl$cluster <- cluster_codes(if (is.null(rows)) clus else clus[rows])
    ## start the frailty variance at the fitted value: rstpm2 otherwise gets
    ## it from a coxph frailty fit, which fails on some data sets
    if (is.null(cl$logtheta)) cl$logtheta <- unname(fit@fullcoef[["logtheta"]])
  }
  cl[[1]] <- if (methods::is(fit, "pstpm2")) rstpm2::pstpm2 else rstpm2::stpm2
  newfit <- tryCatch(suppressWarnings(eval(cl, envir = list(), enclos = env)),
                     error = function(e) NULL)
  if (!is.null(newfit) && isTRUE(fit@frailty) && !isTRUE(newfit@frailty)) newfit <- NULL
  newfit
}
#' @export
sd_refit.pstpm2 <- sd_refit.stpm2
