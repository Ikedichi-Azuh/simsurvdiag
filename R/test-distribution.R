## Diagnostics 1-3: residual uniformity, residual distribution, outliers.

new_sd_test <- function(name, table, p_overall, details = list(), extra = NULL) {
  structure(list(name = name, table = table, p.value = p_overall,
                 details = details, extra = extra), class = "sd_test")
}

#' @export
print.sd_test <- function(x, digits = 3, ...) {
  cat(x$name, "\n", sep = "")
  tab <- x$table
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- lapply(tab[num], signif, digits = digits)
  print(tab, row.names = FALSE)
  if (!is.null(x$p.value)) cat(sprintf("Combined p-value: %s\n", format.pval(x$p.value, digits = digits)))
  if (length(x$details$note)) cat(x$details$note, sep = "\n")
  invisible(x)
}

#' @export
as.data.frame.sd_test <- function(x, ...) x$table

## Null distribution of uniform goodness-of-fit statistics for sample size n,
## cached per n. Used when no refitted simulations are available.
.null_cache <- new.env(parent = emptyenv())
null_gof <- function(n, B = 2000) {
  key <- as.character(n)
  if (!is.null(.null_cache[[key]])) return(.null_cache[[key]])
  ## independent RNG stream so the user's seed state is not consumed
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  set.seed(20261205L)
  m <- t(vapply(seq_len(B), function(b) gof_stats(stats::runif(n)), numeric(3)))
  .null_cache[[key]] <- m
  m
}

gof_stats <- function(u) {
  n <- length(u)
  us <- sort(u)
  i <- seq_len(n)
  ks <- max(i / n - us, us - (i - 1) / n)
  cvm <- 1 / (12 * n) + sum((us - (2 * i - 1) / (2 * n))^2)
  ad <- -n - mean((2 * i - 1) * (log(us) + log(1 - rev(us))))
  c(ks = ks, cvm = cvm, ad = ad)
}

## Monte Carlo upper-tail p-value with the +1 correction
mc_p <- function(obs, null) (1 + sum(null >= obs, na.rm = TRUE)) / (1 + sum(is.finite(null)))

#' Test residual uniformity (diagnostic 1)
#'
#' Kolmogorov-Smirnov, Cramer-von Mises and Anderson-Darling statistics of the
#' randomized residuals against U(0, 1). Each statistic is computed for every
#' randomization; p-values come from the refitted simulations when the
#' `survres` object has them (parametric bootstrap) and otherwise from the
#' exact null for known parameters, then are Cauchy-combined over
#' randomizations and over the three statistics.
#'
#' Without refitting the tests are slightly conservative, because plugging in
#' estimated parameters makes residuals fit better than they would under the
#' true parameters.
#'
#' @param res A `survres` object from [simulate_residuals()].
#' @return An `sd_test` object.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' test_uniformity(res)
#' @export
test_uniformity <- function(res) {
  stopifnot(inherits(res, "survres"))
  n <- nrow(res$u)
  labels <- c("Kolmogorov-Smirnov", "Cramer-von Mises", "Anderson-Darling")
  if (has_refit_null(res)) {
    obs <- obs_avg_stat(res, gof_stats)
    null <- null_avg_stat(res, gof_stats)
    p_each <- vapply(1:3, function(k) mc_p(obs[k], null[, k]), numeric(1))
    stat <- obs
  } else {
    obs <- apply(res$u, 2, gof_stats)
    null <- null_gof(n)
    pv <- matrix(vapply(1:3, function(k) vapply(obs[k, ], mc_p, numeric(1), null = null[, k]),
                        numeric(ncol(obs))), ncol = 3)
    p_each <- apply(pv, 2, cauchy_combine)
    stat <- rowMeans(obs)
  }
  tab <- data.frame(test = labels, statistic = stat, p.value = p_each)
  new_sd_test("Residual uniformity (diagnostic 1)", tab, cauchy_combine(p_each),
              details = list(note = null_note(res)))
}

null_note <- function(res) {
  if (has_refit_null(res))
    sprintf("Null distribution: %d refitted simulations (parametric bootstrap).", n_refit_null(res))
  else "Null distribution: known-parameter U(0,1), conservative because parameters were estimated. Use nsim > 0 with refit = TRUE for exact-size tests."
}

#' Test the shape of the residual distribution (diagnostic 2)
#'
#' On the normal scale \eqn{r = \Phi^{-1}(u)}, which is N(0, 1) under a
#' correct model: a dispersion test (variance of r against 1; values above 1
#' mean the model under-predicts spread in survival times, for example from
#' unmodelled heterogeneity), a Shapiro-Wilk normality test (n <= 5000), and
#' tests of the residual median and quartiles against the risk score by
#' quantile regression (requires quantreg). A residual quartile that trends
#' with risk means the model's time scale is wrong for high or low risk
#' subjects.
#'
#' @inheritParams test_uniformity
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' test_distribution(res)
#' @export
test_distribution <- function(res) {
  stopifnot(inherits(res, "survres"))
  r <- res$r
  n <- nrow(r)
  rows <- list()
  if (has_refit_null(res)) {
    f <- function(u) {
      z <- stats::qnorm(u)
      c(var = stats::var(z), sw = if (length(z) <= 5000) unname(stats::shapiro.test(z)$statistic) else NA)
    }
    obs <- obs_avg_stat(res, f)
    null <- null_avg_stat(res, f)
    pdisp <- min(1, 2 * min(mc_p(obs[1], null[, 1]), mc_p(-obs[1], -null[, 1])))
    rows[[1]] <- data.frame(test = "Dispersion (var of r = 1)", statistic = obs[1], p.value = pdisp)
    if (is.finite(obs[2]))
      rows[[2]] <- data.frame(test = "Shapiro-Wilk normality", statistic = obs[2],
                              p.value = mc_p(-obs[2], -null[, 2]))
  } else {
    v <- apply(r, 2, stats::var)
    pdisp <- vapply(v, function(o) {
      q <- (n - 1) * o
      min(1, 2 * min(stats::pchisq(q, n - 1), stats::pchisq(q, n - 1, lower.tail = FALSE)))
    }, numeric(1))
    rows[[1]] <- data.frame(test = "Dispersion (var of r = 1)", statistic = mean(v),
                            p.value = cauchy_combine(pdisp))
    if (n >= 3 && n <= 5000) {
      sw <- apply(r, 2, stats::shapiro.test)
      rows[[2]] <- data.frame(test = "Shapiro-Wilk normality",
                              statistic = mean(vapply(sw, function(x) unname(x$statistic), numeric(1))),
                              p.value = cauchy_combine(vapply(sw, function(x) x$p.value, numeric(1))))
    }
  }
  if (requireNamespace("quantreg", quietly = TRUE)) {
    for (tau in c(0.25, 0.5, 0.75)) {
      pq <- vapply(seq_len(min(ncol(r), 5)), function(j) qr_slope_p(r[, j], res$risk, tau), numeric(1))
      rows[[length(rows) + 1]] <- data.frame(
        test = sprintf("Quantile %.2f trend vs risk score", tau), statistic = NA_real_,
        p.value = cauchy_combine(pq))
    }
  }
  tab <- do.call(rbind, rows)
  new_sd_test("Residual distribution (diagnostic 2)", tab, cauchy_combine(tab$p.value),
              details = list(note = null_note(res)))
}

qr_slope_p <- function(y, x, tau) {
  fit <- tryCatch(suppressWarnings(quantreg::rq(y ~ x, tau = tau, method = if (length(y) > 5000) "fn" else "br")),
                  error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  s <- tryCatch(summary(fit, se = "nid")$coefficients, error = function(e) NULL,
                warning = function(w) suppressWarnings(summary(fit, se = "nid")$coefficients))
  if (is.null(s)) return(NA_real_)
  s[2, 4]
}

#' Detect outlying observations (diagnostic 3)
#'
#' A subject is an outlier when its survival time is extreme under the fitted
#' model. For an event at time t, the per-subject p-value is
#' \eqn{2 \min(F, 1 - F)} with \eqn{F = 1 - S(t)/S(t_0)}; for a subject
#' censored at c it is \eqn{S(c)/S(t_0)}, the chance of surviving at least
#' that long (a censored subject can only be surprising by living too long).
#' The global test counts randomized residuals outside
#' \eqn{(\alpha/2, 1 - \alpha/2)}, which is Binomial(n, alpha) under the
#' model (the DHARMa outlier test with alpha = 2/(nsim + 1)).
#'
#' @inheritParams test_uniformity
#' @param alpha Two-sided tail mass defining an extreme residual.
#' @param p_adjust Multiplicity adjustment for flagged subjects.
#' @param level Flag subjects whose adjusted p-value is below this.
#' @examples
#' library(rstpm2)
#' d <- sim_cohort(200, seed = 1)
#' fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
#' res <- simulate_residuals(fit, nsim = 0, nrand = 5, seed = 1)
#' test_outliers(res)
#' @export
test_outliers <- function(res, alpha = 2 / 251, p_adjust = "bonferroni", level = 0.05) {
  stopifnot(inherits(res, "survres"))
  u <- res$u
  n <- nrow(u)
  cnt <- colSums(u < alpha / 2 | u > 1 - alpha / 2)
  pb <- vapply(cnt, function(k) stats::binom.test(k, n, alpha)$p.value, numeric(1))
  ev <- res$response$status == 1
  pind <- ifelse(ev, 2 * pmin(res$Fc, 1 - res$Fc), 1 - res$Fc)
  padj <- stats::p.adjust(pmin(pind, 1), method = p_adjust)
  flag <- which(padj < level)
  flagged <- data.frame(row = flag, t0 = res$response$t0[flag], time = res$response$time[flag],
                        status = res$response$status[flag], F = res$Fc[flag],
                        deviance = res$deviance[flag], p = pind[flag], p.adj = padj[flag])
  flagged <- flagged[order(flagged$p), , drop = FALSE]
  tab <- data.frame(test = "Outlier count (binomial)", statistic = mean(cnt),
                    expected = n * alpha, p.value = cauchy_combine(pb))
  out <- new_sd_test("Outliers (diagnostic 3)", tab, tab$p.value,
                     details = list(note = sprintf("%d subject(s) flagged at %s-adjusted p < %g; see $extra.",
                                                   nrow(flagged), p_adjust, level)),
                     extra = flagged)
  out$p_individual <- pind
  out
}
