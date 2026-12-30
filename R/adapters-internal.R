## Internal model accessors. The exported generics in adapters.R cover
## responses, predictions, simulation and refitting; these cover what the
## structural diagnostics need: coefficients, their covariance, the formula,
## the log-likelihood, and refits with a changed formula or data.

sd_coef <- function(fit) UseMethod("sd_coef")
#' @rawNamespace S3method(sd_coef, default)
sd_coef.default <- function(fit) stats::coef(fit)
#' @rawNamespace S3method(sd_coef, stpm2)
sd_coef.stpm2 <- function(fit) fit@fullcoef
#' @rawNamespace S3method(sd_coef, pstpm2)
sd_coef.pstpm2 <- sd_coef.stpm2

## A copy of the fit with its coefficients replaced (for numerical
## derivatives); NULL when the model class does not allow it.
sd_set_coef <- function(fit, cf) UseMethod("sd_set_coef")
#' @rawNamespace S3method(sd_set_coef, default)
sd_set_coef.default <- function(fit, cf) NULL
#' @rawNamespace S3method(sd_set_coef, stpm2)
sd_set_coef.stpm2 <- function(fit, cf) { fit@fullcoef <- cf; fit }
#' @rawNamespace S3method(sd_set_coef, pstpm2)
sd_set_coef.pstpm2 <- sd_set_coef.stpm2

sd_vcov <- function(fit) {
  V <- tryCatch(as.matrix(stats::vcov(fit)), error = function(e) NULL)
  if (is.null(V)) return(NULL)
  nm <- intersect(colnames(V), names(sd_coef(fit)))
  V[nm, nm, drop = FALSE]
}

sd_formula <- function(fit) UseMethod("sd_formula")
#' @rawNamespace S3method(sd_formula, default)
sd_formula.default <- function(fit) stats::formula(fit)
#' @rawNamespace S3method(sd_formula, stpm2)
sd_formula.stpm2 <- function(fit) stats::as.formula(fit@call.formula)
#' @rawNamespace S3method(sd_formula, pstpm2)
sd_formula.pstpm2 <- sd_formula.stpm2

## Negative log-likelihood, NA when the fit failed or diverged.
sd_nll <- function(fit) UseMethod("sd_nll")
#' @rawNamespace S3method(sd_nll, default)
sd_nll.default <- function(fit) -as.numeric(stats::logLik(fit))
#' @rawNamespace S3method(sd_nll, stpm2)
sd_nll.stpm2 <- function(fit) {
  m <- fit@min
  cf <- fit@fullcoef
  if (!is.finite(m) || any(!is.finite(cf)) || max(abs(cf)) > 1e3) return(NA_real_)
  m
}
#' @rawNamespace S3method(sd_nll, pstpm2)
sd_nll.pstpm2 <- sd_nll.stpm2

## Variables of the Surv() response (times and status), to leave out of
## covariate keys.
sd_timevars <- function(fit) all.vars(sd_formula(fit)[[2]])

## Time-varying coefficients (stpm2 tvc) present?
has_tvc <- function(fit) is_stpm2(fit) && !is.null(fit@Call$tvc)

## Refit the original call with modified arguments, on the fitting data.
refit_call <- function(fit, data = sd_data(fit), formula = NULL, ...) UseMethod("refit_call")

#' @rawNamespace S3method(refit_call, default)
refit_call.default <- function(fit, data = sd_data(fit), formula = NULL, ...) {
  cl <- stats::getCall(fit)
  f <- if (is.null(formula)) sd_formula(fit) else formula
  env <- environment(sd_formula(fit))
  if (is.null(env)) env <- globalenv()
  cl$formula <- f
  cl$data <- data
  cl$subset <- NULL
  extra <- list(...)
  for (nm in names(extra)) cl[[nm]] <- extra[[nm]]
  out <- NULL
  utils::capture.output(out <- tryCatch(suppressWarnings(eval(cl, envir = list(), enclos = env)),
                                        error = function(e) NULL))
  out
}

#' @rawNamespace S3method(refit_call, stpm2)
refit_call.stpm2 <- function(fit, data = sd_data(fit), formula = NULL, ...) {
  cl <- fit@Call
  cl[[1]] <- if (methods::is(fit, "pstpm2")) rstpm2::pstpm2 else rstpm2::stpm2
  f <- if (is.null(formula)) stats::as.formula(fit@call.formula) else formula
  env <- environment(stats::as.formula(fit@call.formula))
  if (is.null(env)) env <- globalenv()
  cl$formula <- f
  cl$data <- data
  cl$subset <- NULL
  extra <- list(...)
  for (nm in names(extra)) cl[[nm]] <- extra[[nm]]
  if (isTRUE(fit@frailty) && !"cluster" %in% names(extra)) cl$cluster <- fit@args$cluster
  if (!is.null(cl$cluster)) cl$cluster <- cluster_codes(cl$cluster)
  ## frailty variance starts at the fitted value (see sd_refit.stpm2)
  if (isTRUE(fit@frailty) && is.null(cl$logtheta)) cl$logtheta <- unname(fit@fullcoef[["logtheta"]])
  op <- options(try.outFile = nullfile())
  on.exit(options(op))
  out <- NULL
  utils::capture.output(out <- tryCatch(suppressWarnings(eval(cl, envir = list(), enclos = env)),
                                        error = function(e) NULL))
  out
}
#' @rawNamespace S3method(refit_call, pstpm2)
refit_call.pstpm2 <- refit_call.stpm2

## Diagnostics that need stpm2-specific refits (tvc, baseline df, frailty).
need_stpm2 <- function(fit, what, alt = NULL) {
  if (!is_stpm2(fit))
    stop(what, " needs an rstpm2 stpm2 fit", if (!is.null(alt)) paste0("; ", alt), ".", call. = FALSE)
}

## Find the data a model was fitted to: evaluate the call's `data` argument
## in the formula's environment, then in the frames of the current call
## stack (innermost first), then in the global environment.
find_fit_data <- function(fit, data_expr, what) {
  envs <- c(list(environment(stats::formula(fit))), rev(sys.frames()), list(globalenv()))
  for (e in envs) {
    if (is.null(e)) next
    d <- tryCatch(eval(data_expr, e), error = function(err) NULL)
    if (is.data.frame(d)) return(as.data.frame(d))
  }
  stop("The data used to fit the ", what, " could not be found; keep it available under the same name.",
       call. = FALSE)
}
