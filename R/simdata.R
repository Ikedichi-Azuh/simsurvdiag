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
#' @param frailty_var Variance of the frailty across hospitals.
#' @param frailty_dist `"gamma"` (mean-1 gamma frailty) or `"lognormal"`
#'   (log frailty normal with variance `frailty_var`).
#' @param calendar_effect Amplitude of an unmodelled calendar-time effect on
#'   the log hazard, \eqn{a \sin(2\pi\, entry\_date / 5)}, which makes
#'   residuals of subjects entering at similar dates alike.
#' @param spatial_var,spatial_range Variance and range of an unmodelled
#'   Gaussian random field (exponential covariance) on the log hazard over
#'   the subjects' coordinates `x`, `y` in the unit square.
#' @param n_hospital Number of hospitals.
#' @param cens_max Upper limit of uniform random censoring; 0 for none.
#' @param admin_end Administrative end of follow-up.
#' @param seed Optional seed.
#' @return A data frame with `id`, `hospital`, `entry_date`, `x`, `y`,
#'   `age`, `trt`, `time`, `status`.
#' @examples
#' d <- sim_cohort(100, seed = 1)
#' head(d)
#' @export
sim_cohort <- function(n = 500, lambda = 0.1, gamma = 1.2, beta_age = 0.4, beta_age2 = 0,
                       beta_trt = -0.5, delta_trt = 0, frailty_var = 0,
                       frailty_dist = c("gamma", "lognormal"), n_hospital = 20,
                       calendar_effect = 0, spatial_var = 0, spatial_range = 0.2,
                       cens_max = 15, admin_end = 10, seed = NULL) {
  frailty_dist <- match.arg(frailty_dist)
  if (!is.null(seed)) set.seed(seed)
  age <- stats::rnorm(n, 60, 10)
  trt <- stats::rbinom(n, 1, 0.5)
  hosp <- sample.int(n_hospital, n, replace = TRUE)
  z <- if (frailty_var > 0) {
    zk <- if (frailty_dist == "gamma") {
      stats::rgamma(n_hospital, shape = 1 / frailty_var, rate = 1 / frailty_var)
    } else exp(stats::rnorm(n_hospital, 0, sqrt(frailty_var)))
    zk[hosp]
  } else rep(1, n)
  ## random draws in the original order so seeds reproduce earlier versions
  U <- stats::runif(n)
  cc <- if (cens_max > 0) stats::runif(n, 0, cens_max) else rep(Inf, n)
  cc <- pmin(cc, admin_end)
  entry <- sort(stats::runif(n, 0, 5))
  xy <- matrix(stats::runif(2 * n), n, 2)
  a <- (age - 60) / 10
  eta <- beta_age * a + beta_age2 * a^2 + beta_trt * trt + calendar_effect * sin(2 * pi * entry / 5)
  if (spatial_var > 0) {
    D <- as.matrix(stats::dist(xy))
    L <- chol(spatial_var * exp(-D / spatial_range) + diag(1e-8, n))
    eta <- eta + as.numeric(crossprod(L, stats::rnorm(n)))
  }
  g <- gamma + delta_trt * trt
  tt <- (-log(U) / (lambda * z * exp(eta)))^(1 / g)
  data.frame(id = seq_len(n), hospital = factor(hosp),
             entry_date = entry, x = xy[, 1], y = xy[, 2],
             age = age, trt = trt, time = pmin(tt, cc), status = as.integer(tt <= cc))
}

#' Simulate recurrent-event data
#'
#' Subjects with age and treatment experience recurrent events on the
#' calendar timescale with Weibull baseline cumulative hazard
#' \eqn{\lambda t^\gamma}, a subject-level frailty and uniform follow-up.
#' Returned in counting-process form, one row per interval between events,
#' for `stpm2(Surv(start, stop, event) ~ ..., cluster = "id",
#' recurrent = TRUE)`.
#'
#' @param n Number of subjects.
#' @param lambda,gamma Weibull scale and shape of the baseline cumulative hazard.
#' @param beta_age,beta_age2,beta_trt Log rate ratios for age (per 10 years
#'   from 60), its square, and treatment.
#' @param frailty_var Frailty variance (0 for none).
#' @param frailty_dist `"gamma"` (mean 1) or `"lognormal"` (log frailty
#'   normal with variance `frailty_var`, as in rstpm2).
#' @param follow_up Range of the uniform follow-up time.
#' @param seed Optional seed.
#' @return A data frame with `id`, `age`, `trt`, `start`, `stop`, `event`
#'   and `enum` (interval number).
#' @examples
#' d <- sim_recurrent(20, seed = 1)
#' head(d)
#' @export
sim_recurrent <- function(n = 300, lambda = 0.5, gamma = 1.2, beta_age = 0.3, beta_age2 = 0,
                          beta_trt = -0.5, frailty_var = 0.5,
                          frailty_dist = c("gamma", "lognormal"), follow_up = c(2, 5), seed = NULL) {
  frailty_dist <- match.arg(frailty_dist)
  if (!is.null(seed)) set.seed(seed)
  age <- stats::rnorm(n, 60, 10)
  trt <- stats::rbinom(n, 1, 0.5)
  z <- if (frailty_var > 0) {
    if (frailty_dist == "gamma") stats::rgamma(n, shape = 1 / frailty_var, rate = 1 / frailty_var)
    else exp(stats::rnorm(n, 0, sqrt(frailty_var)))
  } else rep(1, n)
  fu <- stats::runif(n, follow_up[1], follow_up[2])
  a <- (age - 60) / 10
  rate <- lambda * exp(beta_age * a + beta_age2 * a^2 + beta_trt * trt) * z
  rows <- lapply(seq_len(n), function(i) {
    H <- 0; t <- 0; ev <- numeric(0)
    repeat {
      H <- H + stats::rexp(1)
      t <- (H / rate[i])^(1 / gamma)
      if (t >= fu[i]) break
      ev <- c(ev, t)
    }
    st <- c(0, ev); en <- c(ev, fu[i])
    data.frame(id = i, age = age[i], trt = trt[i], start = st, stop = en,
               event = c(rep(1L, length(ev)), 0L), enum = seq_along(st))
  })
  do.call(rbind, rows)
}
