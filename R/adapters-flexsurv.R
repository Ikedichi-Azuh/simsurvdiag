## ---------------------------------------------------------------------------
## flexsurv methods (flexsurvreg, including flexsurvspline fits)
## ---------------------------------------------------------------------------

#' @export
sd_data.flexsurvreg <- function(fit, ...) {
  d <- find_fit_data(fit, fit$call$data, "flexsurv model")
  d <- as.data.frame(d)
  rn <- rownames(fit$data$m)
  if (!is.null(rn) && all(rn %in% rownames(d)) && length(rn) < nrow(d)) d <- d[rn, , drop = FALSE]
  if (nrow(d) != nrow(fit$data$Y))
    stop("The fitting data do not match the flexsurv fit (rows removed by `subset` or missing values?).",
         call. = FALSE)
  d
}

#' @export
sd_response.flexsurvreg <- function(fit, ...) {
  Y <- fit$data$Y
  if (any(!Y[, "status"] %in% c(0, 1)))
    stop("Interval-censored flexsurv fits are not supported.", call. = FALSE)
  data.frame(t0 = as.numeric(Y[, "start"]), time = as.numeric(Y[, "stop"]), status = as.numeric(Y[, "status"]))
}

## Distribution parameters (natural scale) for each row of newdata.
flexsurv_pars <- function(fit, newdata, est = fit$res.t[, "est"]) {
  dl <- fit$dlist
  X <- flexsurv_X(fit, newdata)
  beta <- est[fit$covpars]
  n <- nrow(newdata)
  out <- lapply(seq_along(dl$pars), function(i) {
    p <- dl$pars[i]
    lp <- rep(est[[p]], n)
    idx <- fit$mx[[p]]
    if (length(idx) && length(beta)) lp <- lp + as.numeric(X[, idx, drop = FALSE] %*% beta[idx])
    dl$inv.transforms[[i]](lp)
  })
  stats::setNames(out, dl$pars)
}

flexsurv_X <- function(fit, newdata) {
  if (!length(fit$covpars)) return(matrix(0, nrow(newdata), 0))
  f <- utils::getFromNamespace("form.model.matrix", "flexsurv")
  X <- f(fit, as.data.frame(newdata))
  attr(X, "newdata") <- NULL
  as.matrix(X)
}

#' @export
sd_predict.flexsurvreg <- function(fit, newdata = NULL, times, type = c("surv", "cumhaz", "hazard"),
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
  est <- list(...)$est
  pars <- flexsurv_pars(fit, newdata[pos, , drop = FALSE], est = if (is.null(est)) fit$res.t[, "est"] else est)
  fn <- if (type == "hazard") fit$dfns$h else fit$dfns$H
  val <- do.call(fn, c(list(times[pos]), pars, fit$aux))
  if (type == "surv") val <- exp(-val)
  out[pos] <- as.numeric(val)
  out
}

#' @export
sd_simulate.flexsurvreg <- function(fit, nsim = 1, newdata = NULL, t0 = NULL, ...) {
  sd_simulate.default(fit, nsim = nsim, newdata = newdata, t0 = t0, ...)
}

#' @export
sd_refit.flexsurvreg <- function(fit, response, data = NULL, ...) {
  d <- if (is.null(data)) sd_data(fit) else data
  d$.sd_t0 <- response$t0
  d$.sd_time <- response$time
  d$.sd_status <- response$status
  f <- stats::formula(fit)
  f[[2]] <- if (any(response$t0 > 0)) quote(survival::Surv(.sd_t0, .sd_time, .sd_status))
            else quote(survival::Surv(.sd_time, .sd_status))
  refit_call(fit, data = d, formula = f)
}

#' @rawNamespace S3method(sd_coef, flexsurvreg)
sd_coef.flexsurvreg <- function(fit) fit$res.t[, "est"]

#' @rawNamespace S3method(sd_set_coef, flexsurvreg)
sd_set_coef.flexsurvreg <- function(fit, cf) {
  fit$res.t[names(cf), "est"] <- cf
  fit$coefficients[names(cf)] <- cf
  fit
}

#' @rawNamespace S3method(sd_formula, flexsurvreg)
sd_formula.flexsurvreg <- function(fit) stats::formula(fit)

#' @rawNamespace S3method(sd_nll, flexsurvreg)
sd_nll.flexsurvreg <- function(fit) -fit$loglik
