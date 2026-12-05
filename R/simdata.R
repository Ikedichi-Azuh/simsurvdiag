#' Simulate a cohort with known faults for testing diagnostics
#'
#' Event times follow a Weibull model with cumulative hazard
#' \eqn{H(t) = \lambda z t^{\gamma_i} \exp(\eta)}, where
#' \eqn{\eta = \beta_{age}(age - 60)/10 + \beta_{age2}((age - 60)/10)^2 + \beta_{trt} trt}
#' and \eqn{\gamma_i = \gamma} for controls and \eqn{\gamma + \delta} for
#' treated subjects (so \eqn{\delta \ne 0} gives a non-proportional treatment
#' effect), and \eqn{z} is a gamma frailty shared by subjects in the same
#' hospital. Each argument that plants a fault defaults to "no fault".
#'
#' @param n Number of subjects.
#' @param lambda,gamma Weibull scale and shape.
#' @param beta_age Log hazard ratio per 10 years of age.
#' @param beta_age2 Coefficient of the squared age term (non-linear effect).
#' @param beta_trt Log hazard ratio for treatment.
#' @param delta_trt Shape difference for treated subjects (non-PH).
#' @param frailty_var Variance of the gamma frailty across hospitals.
#' @param n_hospital Number of hospitals.
#' @param cens_max Upper limit of uniform random censoring; 0 for none.
#' @param admin_end Administrative end of follow-up.
#' @param seed Optional seed.
#' @return A data frame with `id`, `hospital`, `entry_date`, `age`, `trt`,
#'   `time`, `status`.
#' @export
sim_cohort <- function(n = 500, lambda = 0.1, gamma = 1.2, beta_age = 0.4, beta_age2 = 0,
                       beta_trt = -0.5, delta_trt = 0, frailty_var = 0, n_hospital = 20,
                       cens_max = 15, admin_end = 10, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  age <- stats::rnorm(n, 60, 10)
  trt <- stats::rbinom(n, 1, 0.5)
  hosp <- sample.int(n_hospital, n, replace = TRUE)
  z <- if (frailty_var > 0) {
    stats::rgamma(n_hospital, shape = 1 / frailty_var, rate = 1 / frailty_var)[hosp]
  } else rep(1, n)
  a <- (age - 60) / 10
  eta <- beta_age * a + beta_age2 * a^2 + beta_trt * trt
  g <- gamma + delta_trt * trt
  tt <- (-log(stats::runif(n)) / (lambda * z * exp(eta)))^(1 / g)
  cc <- if (cens_max > 0) stats::runif(n, 0, cens_max) else rep(Inf, n)
  cc <- pmin(cc, admin_end)
  data.frame(id = seq_len(n), hospital = factor(hosp),
             entry_date = sort(stats::runif(n, 0, 5)),
             age = age, trt = trt, time = pmin(tt, cc), status = as.integer(tt <= cc))
}
