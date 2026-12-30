#' Run all applicable diagnostics
#'
#' Simulates residuals once and runs every diagnostic that applies to the
#' model and the information supplied: diagnostics 1-9, 15 and 16 always;
#' cluster dependence (14) and heterogeneity (11) when a cluster is given or
#' the fit has a frailty; frailty adequacy (10) for frailty fits; temporal
#' (12) and spatial (13) autocorrelation when a calendar time or coordinates
#' are given. A diagnostic that fails to run is reported, not fatal.
#'
#' For recurrent-event fits (`recurrent = TRUE`, or several events per
#' subject with `id` given), residuals are per interval between events;
#' survival calibration (4) and concordance (16) do not apply, and without
#' a frailty the subject is used as the cluster for diagnostics 11 and 14,
#' which then test whether a subject frailty is needed.
#'
#' For frailty fits, baseline hazard (6) and time-dependent effects (8) need
#' several refits of the model and are left out here, as is influence (15);
#' run [check_baseline()], [check_tvc()] and [influence_survres()] on their own.
#'
#' @param fit A fitted model (an `stpm2` or `pstpm2` object), or a `survres`
#'   object from [simulate_residuals()] to reuse its simulations.
#' @param cluster,time,coords Optional cluster identifier, calendar time and
#'   coordinates, as for [test_cluster()], [test_temporal()] and
#'   [test_spatial()].
#' @param level Significance level used for the flag column.
#' @param ... Passed to [simulate_residuals()] (for example `nsim`, `nrand`,
#'   `seed`, `id`).
#' @return An object of class `sd_diagnosis`: `$summary`, a data frame with
#'   one row per diagnostic, and `$results`, the full result objects, each
#'   with its own `print()` and `plot()` method. `plot()` draws the default
#'   residual page followed by the plot of every flagged diagnostic.
#' @examples
#' \donttest{
#' d <- sim_cohort(400, seed = 1)
#' fit <- rstpm2::stpm2(survival::Surv(time, status) ~ age + trt, data = d, df = 3)
#' dx <- diagnose(fit, cluster = "hospital", time = "entry_date", coords = c("x", "y"),
#'                nsim = 49, seed = 1)
#' dx
#' }
#' @export
diagnose <- function(fit, cluster = NULL, time = NULL, coords = NULL, level = 0.05, ...) {
  res <- if (inherits(fit, "survres")) fit else simulate_residuals(fit, ...)
  frail <- !is.null(frailty_par(res$fit))
  rec <- isTRUE(res$recurrent)
  ## for recurrent events without a frailty, the subject is the natural cluster
  if (rec && !frail && is.null(cluster)) cluster <- res$subject
  steps <- list(
    "1"  = list("Residual uniformity", function() test_uniformity(res)),
    "2"  = list("Residual distribution", function() test_distribution(res)),
    "3"  = list("Outliers", function() test_outliers(res)),
    "4"  = if (!rec) list("Survival calibration", function() calibrate_survival(res)),
    "5"  = list("Cumulative hazard calibration", function() calibrate_cumhaz(res)),
    "6"  = if (!frail) list("Baseline hazard", function() check_baseline(res)),
    "7"  = list("Functional form", function() check_functional_form(res)),
    "8"  = if (!frail && is_stpm2(res$fit)) list("Time-dependent effects", function() check_tvc(res)),
    "9"  = list("Proportional hazards", function() test_ph(res)),
    "10" = if (frail) list("Frailty distribution", function() check_frailty(res)),
    "11" = if (!frail && (is_stpm2(res$fit) || !is.null(cluster))) list("Unexplained heterogeneity", function() test_heterogeneity(res, cluster)),
    "12" = if (!is.null(time)) list("Temporal autocorrelation", function() test_temporal(res, time)),
    "13" = if (!is.null(coords)) list("Spatial autocorrelation", function() test_spatial(res, coords)),
    "14" = if (frail || !is.null(cluster)) list("Cluster dependence", function() test_cluster(res, cluster)),
    "15" = if (!frail) list("Influential observations", function() influence_survres(res)),  # frailty: refits, run yourself
    "16" = if (!rec) list("Concordance", function() concordance_index(res)),
    "17" = if (rec) list("Event dependence", function() check_event_dependence(res))
  )
  steps <- Filter(Negate(is.null), steps)
  results <- list(); rows <- list()
  for (k in names(steps)) {
    r <- tryCatch(suppressWarnings(steps[[k]][[2]]()), error = function(e) e)
    results[[k]] <- r
    rows[[k]] <- summary_row(k, steps[[k]][[1]], r, level)
  }
  summ <- do.call(rbind, rows)
  rownames(summ) <- NULL
  skipped <- setdiff(as.character(c(1:16, if (rec) 17)), names(steps))
  structure(list(summary = summ, results = results, residuals = res, level = level,
                 skipped = skipped), class = "sd_diagnosis")
}

summary_row <- function(k, name, r, level) {
  if (inherits(r, "error"))
    return(data.frame(diagnostic = as.integer(k), name = name, p.value = NA_real_, result = "not run",
                      detail = conditionMessage(r)))
  p <- r$p.value
  detail <- ""
  if (k == "15") {
    nf <- sum(r$extra$flagged)
    return(data.frame(diagnostic = 15L, name = name, p.value = NA_real_,
                      result = if (nf > 0) "check" else "ok",
                      detail = sprintf("%d influential subject(s)", nf)))
  }
  if (k == "16") {
    return(data.frame(diagnostic = 16L, name = name, p.value = NA_real_, result = "info",
                      detail = sprintf("Harrell's C %.3f (%.3f-%.3f)", r$table$estimate[1], r$table$lower[1],
                                       r$table$upper[1])))
  }
  if (k == "3") detail <- sprintf("%d subject(s) flagged", nrow(r$extra))
  if (k %in% c("7", "8", "9") && !is.null(r$table$p.value)) {
    tb <- r$table
    lab <- tb[[1]]
    worst <- which.min(tb$p.value)
    if (length(worst)) detail <- sprintf("smallest p: %s (%s)", lab[worst], format.pval(tb$p.value[worst], digits = 2))
  }
  if (k == "10") detail <- sprintf("AIC prefers %s", r$extra$aic$distribution[which.min(r$extra$aic$AIC)])
  if (k == "14") detail <- sprintf("residual ICC %.3f", r$icc)
  data.frame(diagnostic = as.integer(k), name = name, p.value = if (length(p)) p[1] else NA_real_,
             result = if (!length(p) || is.na(p[1])) "not run" else if (p[1] < level) "FLAG" else "ok",
             detail = detail)
}

#' @export
print.sd_diagnosis <- function(x, ...) {
  s <- x$summary
  cat("simsurvdiag: model diagnostics\n")
  res <- x$residuals
  units <- if (isTRUE(res$recurrent))
    sprintf("Recurrent events: %d subjects, %d intervals", length(unique(res$subject)), nrow(res$response))
  else sprintf("%d subjects", nrow(res$response))
  cat(sprintf("%s, %d events; %d randomizations, %d simulations%s.\n\n", units,
              sum(res$response$status), res$nrand, res$nsim, if (isTRUE(res$refit)) " with refit" else ""))
  ## one line per diagnostic, built by hand so a narrow console never wraps
  ## the table into separate blocks
  pv <- ifelse(is.na(s$p.value), "", format.pval(s$p.value, digits = 2, eps = 1e-4))
  det <- ifelse(is.na(s$detail), "", s$detail)
  det <- ifelse(nchar(det) > 40, paste0(substr(det, 1, 37), "..."), det)
  w <- max(nchar(s$name), 10)
  cat(sprintf("%3s  %-*s  %-7s %-6s %s\n", "#", w, "Diagnostic", "p", "Result", "Detail"))
  cat(sprintf("%3s  %-*s  %-7s %-6s %s\n", s$diagnostic, w, s$name, pv, s$result, det), sep = "")
  nflag <- sum(s$result == "FLAG")
  cat(sprintf("\n%d of %d tests flagged at level %g.", nflag, sum(!is.na(s$p.value)), x$level))
  if (length(x$skipped))
    cat(sprintf("\nNot run (not applicable to this model, no data given, or slow refits for frailty fits: run check_baseline(), check_tvc() and influence_survres() yourself): %s.",
                paste(x$skipped, collapse = ", ")))
  cat("\nSee x$results[[\"<number>\"]] for details and plot() for the flagged diagnostics.\n")
  invisible(x)
}

#' @export
plot.sd_diagnosis <- function(x, ask = grDevices::dev.interactive(), ...) {
  if (ask) {
    op <- graphics::par(ask = TRUE)
    on.exit(graphics::par(op))
  }
  graphics::plot(x$residuals)
  flagged <- x$summary$diagnostic[x$summary$result %in% c("FLAG", "check")]
  for (k in as.character(flagged)) {
    r <- x$results[[k]]
    if (!inherits(r, "error") && !identical(class(r), "sd_test")) {
      op2 <- graphics::par(no.readonly = TRUE)
      try(graphics::plot(r), silent = TRUE)
      graphics::par(op2)
    }
  }
  invisible(x)
}
