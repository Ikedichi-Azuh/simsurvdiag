## ---------------------------------------------------------------------------
## coxph methods (survival package). The baseline cumulative hazard is the
## Breslow estimate, so predictions are step functions in time; the hazard
## is a kernel-smoothed version, used only where its scale cancels (relative
## hazards in risk sets).
## ---------------------------------------------------------------------------

stopifnot_coxph <- function(fit) {
  if (!is.null(fit$strata) || any(grepl("strata\\(", deparse(stats::formula(fit)))))
    stop("Stratified Cox models are not supported yet.", call. = FALSE)
  if (any(grepl("frailty|tt\\(", deparse(stats::formula(fit)))))
    stop("Cox models with frailty() or tt() terms are not supported.", call. = FALSE)
  invisible(TRUE)
}

#' @export
sd_data.coxph <- function(fit, ...) {
  d <- find_fit_data(fit, fit$call$data, "Cox model")
  d <- as.data.frame(d)
  if (!is.null(fit$na.action)) d <- d[-as.integer(fit$na.action), , drop = FALSE]
  if (nrow(d) != fit$n)
    stop("The fitting data do not match the Cox fit (rows removed by `subset`?).", call. = FALSE)
  d
}

#' @export
sd_response.coxph <- function(fit, ...) {
  stopifnot_coxph(fit)
  y <- fit$y
  if (is.null(y)) y <- stats::model.response(stats::model.frame(fit))
  y <- as.matrix(y)
  if (ncol(y) == 3) data.frame(t0 = y[, 1], time = y[, 2], status = y[, 3])
  else data.frame(t0 = 0, time = y[, 1], status = y[, 2])
}

## Breslow baseline (at covariates zero) as a step function, plus a smoothed
## baseline hazard.
coxph_baseline <- function(fit) {
  bh <- survival::basehaz(fit, centered = FALSE)
  tt <- bh$time; H <- bh$hazard
  keep <- c(TRUE, diff(H) > 0)
  tt <- tt[keep]; H <- H[keep]
  Hfun <- stats::stepfun(tt, c(0, H))
  dH <- diff(c(0, H))
  b <- max(diff(range(tt)) / 10, 1e-8)
  hfun <- function(t) vapply(t, function(s) {
    w <- pmax(0, 1 - ((s - tt) / b)^2) * 0.75 / b
    max(sum(w * dH), 1e-12)
  }, numeric(1))
  list(H = Hfun, h = hfun)
}

coxph_lp <- function(fit, newdata) {
  cf <- stats::coef(fit)
  if (!length(cf)) return(rep(0, nrow(newdata)))
  tt <- stats::delete.response(stats::terms(fit))
  X <- stats::model.matrix(tt, stats::model.frame(tt, newdata, na.action = stats::na.pass,
                                                    xlev = fit$xlevels))
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  as.numeric(X[, names(cf), drop = FALSE] %*% ifelse(is.na(cf), 0, cf))
}

#' @export
sd_predict.coxph <- function(fit, newdata = NULL, times, type = c("surv", "cumhaz", "hazard"),
                             marginal = FALSE, ...) {
  type <- match.arg(type)
  stopifnot_coxph(fit)
  if (is.null(newdata)) newdata <- sd_data(fit)
  n <- nrow(newdata)
  times <- rep_len(times, n)
  b <- coxph_baseline(fit)
  r <- exp(coxph_lp(fit, newdata))
  switch(type,
         cumhaz = b$H(times) * r,
         surv = exp(-b$H(times) * r),
         hazard = b$h(times) * r)
}

#' @export
sd_refit.coxph <- function(fit, response, data = NULL, ...) {
  d <- if (is.null(data)) sd_data(fit) else data
  d$.sd_t0 <- response$t0
  d$.sd_time <- response$time
  d$.sd_status <- response$status
  f <- stats::formula(fit)
  f[[2]] <- if (any(response$t0 > 0)) quote(survival::Surv(.sd_t0, .sd_time, .sd_status))
            else quote(survival::Surv(.sd_time, .sd_status))
  refit_call(fit, data = d, formula = f)
}

#' @export
sd_simulate.coxph <- function(fit, nsim = 1, newdata = NULL, t0 = NULL, ...) {
  sd_simulate.default(fit, nsim = nsim, newdata = newdata, t0 = t0, ...)
}

#' @rawNamespace S3method(sd_nll, coxph)
sd_nll.coxph <- function(fit) -fit$loglik[length(fit$loglik)]
