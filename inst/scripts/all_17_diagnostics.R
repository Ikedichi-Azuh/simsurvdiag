## =====================================================================
## simsurvdiag: all 17 diagnostics on simulated and real data
##
## Part 1  Simulated data where the truth is known.
##         a) A correctly specified model: diagnostics should stay quiet.
##         b) One planted problem at a time: the diagnostic aimed at that
##            problem should flag it.
## Part 2  Frailty and recurrent-event fits (including 6, 8 and 15, which
##         diagnose() leaves out for frailty fits because they need refits).
## Part 3  Real data: rstpm2::brcancer and survival::cgd.
##
## Run time: about 5-10 minutes on a laptop.
## =====================================================================

library(simsurvdiag)   # also loads rstpm2 and survival
set.seed(2026)
NSIM <- 99             # simulations per model (refits); lower for speed

## p-value (or flag) from any diagnostic result
pval <- function(r) {
  if (inherits(r, "error")) return(NA_real_)
  if (!is.null(r$p.value)) return(r$p.value[1])
  NA_real_
}
flag <- function(p, level = 0.05) ifelse(is.na(p), "-", ifelse(p < level, "FLAG", "ok"))
try_run <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) e)

## ---------------------------------------------------------------------
## Part 1a. Correct model on clean data
## ---------------------------------------------------------------------
## Weibull baseline, linear age, PH treatment, no frailty, no calendar or
## spatial effects. All diagnostics should be "ok" (about 1 in 20 tests
## flags by chance at level 0.05).
d0  <- sim_cohort(800, seed = 1)
fit0 <- stpm2(Surv(time, status) ~ age + trt, data = d0, df = 3)
res0 <- simulate_residuals(fit0, nsim = NSIM, seed = 1)
dx0 <- diagnose(res0, cluster = "hospital", time = "entry_date", coords = c("x", "y"))
dx0
plot(res0)

## ---------------------------------------------------------------------
## Part 1b. One planted problem at a time
## ---------------------------------------------------------------------
## Each data set has one thing wrong with the same simple model
## (age + trt, df = 3). The table at the end shows the p-value of the
## diagnostic aimed at that problem, next to its p-value on clean data.

## baseline hazard that a df = 1 spline (a Weibull) cannot follow:
## high early hazard that falls, then rises again
sim_bathtub <- function(n, seed) {
  set.seed(seed)
  age <- rnorm(n, 60, 10); trt <- rbinom(n, 1, 0.5)
  eta <- 0.4 * (age - 60) / 10 - 0.5 * trt
  grid <- seq(0, 30, length.out = 3001)
  H0 <- 0.3 * (1 - exp(-3 * grid)) + 0.002 * grid^2.5
  tt <- approx(H0, grid, -log(runif(n)) / exp(eta), rule = 2)$y
  cc <- pmin(runif(n, 0, 15), 10)
  data.frame(age, trt, time = pmin(tt, cc), status = as.integer(tt <= cc))
}

## a few low-risk subjects with events far too early for their risk
## With 800 subjects and a Bonferroni correction only very extreme cases
## flag. A flexible spline baseline also bends towards extreme event times
## (they set its boundary knots), which hides them further. So look at the
## ranking of the individual p-values, not only at the flags.
plant_outliers <- function(d, k = 5) {
  low <- order(d$age + 100 * d$trt)[seq_len(k)]   # lowest-risk subjects
  d$time[low] <- 0.0005; d$status[low] <- 1
  attr(d, "planted") <- low
  d
}

problems <- list(
  list(no = 3,  what = "Outlying subjects (5 planted)",
       data = plant_outliers(sim_cohort(800, seed = 3)),
       run = function(r) test_outliers(r)),
  list(no = 4,  what = "Curved age effect -> survival calibration",
       data = sim_cohort(800, beta_age = 0.2, beta_age2 = 0.6, seed = 4),
       run = function(r) calibrate_survival(r)),
  list(no = 5,  what = "Curved age effect -> cum. hazard calibration",
       data = sim_cohort(800, beta_age = 0.2, beta_age2 = 0.6, seed = 4),
       run = function(r) calibrate_cumhaz(r)),
  list(no = 6,  what = "Bathtub baseline, model df = 1",
       data = sim_bathtub(800, seed = 6), df = 1,
       run = function(r) check_baseline(r)),
  list(no = 7,  what = "Curved age effect, modelled as linear",
       data = sim_cohort(800, beta_age = 0.2, beta_age2 = 0.6, seed = 7),
       run = function(r) check_functional_form(r)),
  list(no = 8,  what = "Treatment effect changes over time",
       data = sim_cohort(800, delta_trt = 0.8, seed = 8),
       run = function(r) check_tvc(r)),
  list(no = 9,  what = "Non-proportional hazards for treatment",
       data = sim_cohort(800, delta_trt = 0.8, seed = 9),
       run = function(r) test_ph(r)),
  list(no = 11, what = "Hospital frailty left out of the model",
       data = sim_cohort(800, frailty_var = 0.6, seed = 11),
       run = function(r) test_heterogeneity(r, "hospital")),
  list(no = 12, what = "Calendar-time trend left out",
       data = sim_cohort(800, calendar_effect = 0.8, seed = 12),
       run = function(r) test_temporal(r, "entry_date")),
  list(no = 13, what = "Spatial effect left out",
       data = sim_cohort(800, spatial_var = 0.8, seed = 13),
       run = function(r) test_spatial(r, c("x", "y"))),
  list(no = 14, what = "Hospital frailty -> cluster dependence",
       data = sim_cohort(800, frailty_var = 0.6, seed = 11),
       run = function(r) test_cluster(r, "hospital")),
  list(no = 15, what = "Outlying subjects -> influence",
       data = plant_outliers(sim_cohort(800, seed = 3)),
       run = function(r) influence_survres(r))
)

## p-values on clean data (dx0), for comparison
p_clean <- setNames(dx0$summary$p.value, dx0$summary$diagnostic)
d0_df1  <- stpm2(Surv(time, status) ~ age + trt, data = d0, df = 1)   # Weibull truth: df = 1 is right
p_clean["6"] <- pval(check_baseline(simulate_residuals(d0_df1, nsim = NSIM, seed = 1)))

planted <- do.call(rbind, lapply(problems, function(pr) {
  dat <- pr$data
  fit <- eval(bquote(stpm2(Surv(time, status) ~ age + trt, data = dat,
                           df = .(if (is.null(pr$df)) 3 else pr$df))))
  res <- simulate_residuals(fit, nsim = NSIM, seed = 1)
  r <- try_run(pr$run(res))
  p <- pval(r)
  ## 3 and 15 point at individual subjects: report how many of the
  ## planted ones they pick out
  res_flag <- if (pr$no == 3 && !inherits(r, "error")) {
    top <- order(r$p_individual)[1:5]
    sprintf("%d of 5 planted are the 5 smallest p; %d flagged after Bonferroni",
            sum(top %in% attr(dat, "planted")), nrow(r$extra))
  } else if (pr$no == 15 && !inherits(r, "error")) {
    top <- r$extra$id[order(-r$extra$LD)][1:5]
    sprintf("%d of 5 planted in top 5", sum(top %in% attr(dat, "planted")))
  } else flag(p)
  cat(sprintf("diagnostic %2d done\n", pr$no))
  data.frame(diagnostic = pr$no, planted_problem = pr$what,
             p_clean = signif(p_clean[as.character(pr$no)], 2),
             p_planted = signif(p, 2), result = res_flag)
}))
planted

## ---------------------------------------------------------------------
## Part 2a. Shared frailty fit (hospital frailty in the model)
## ---------------------------------------------------------------------
## Correct model for the frailty data above: diagnostics should be quiet,
## including frailty distribution (10) and cluster dependence (14).
df_ <- sim_cohort(800, frailty_var = 0.6, seed = 11)
fitF <- stpm2(Surv(time, status) ~ age + trt, data = df_, df = 3,
              cluster = df_$hospital, RandDist = "Gamma")
resF <- simulate_residuals(fitF, nsim = 49, seed = 1)
dxF <- diagnose(resF, time = "entry_date", coords = c("x", "y"))
dxF
## the three that need refits, run by hand
check_baseline(resF)
check_tvc(resF)
infF <- influence_survres(resF)
infF
plot(infF)

## Wrong frailty distribution: lognormal truth, gamma fit (diagnostic 10)
dln <- sim_cohort(800, frailty_var = 1.2, frailty_dist = "lognormal", n_hospital = 40, seed = 10)
fitLN <- stpm2(Surv(time, status) ~ age + trt, data = dln, df = 3,
               cluster = dln$hospital, RandDist = "Gamma")
check_frailty(simulate_residuals(fitLN, nsim = 0, seed = 1))

## ---------------------------------------------------------------------
## Part 2b. Recurrent events with a subject frailty
## ---------------------------------------------------------------------
## Correct model: event dependence (17) should be ok.
dr <- sim_recurrent(300, frailty_var = 0.5, seed = 17)
fitR <- stpm2(Surv(start, stop, event) ~ age + trt, data = dr, df = 3,
              cluster = dr$id, RandDist = "Gamma", recurrent = TRUE)
resR <- simulate_residuals(fitR, nsim = 0, seed = 1)
dxR <- diagnose(resR)
dxR

## Planted event dependence: the first two events each raise the hazard
## of the next (capped, so the process cannot run away)
sim_dependent <- function(n, boost = 0.5, seed) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    age <- rnorm(1, 60, 10); trt <- rbinom(1, 1, 0.5)
    z <- rgamma(1, 2, 2); fu <- runif(1, 2, 5)
    t0 <- 0; k <- 0; rows <- list()
    repeat {
      rate <- 0.5 * z * exp(0.3 * (age - 60) / 10 - 0.5 * trt + boost * min(k, 2))
      t1 <- t0 + rexp(1, rate)
      if (t1 >= fu) { rows[[k + 1]] <- c(t0, fu, 0); break }
      rows[[k + 1]] <- c(t0, t1, 1); t0 <- t1; k <- k + 1
    }
    m <- do.call(rbind, rows)
    data.frame(id = i, age, trt, start = m[, 1], stop = m[, 2], event = m[, 3])
  }))
}
dd <- sim_dependent(300, seed = 18)
fitD <- stpm2(Surv(start, stop, event) ~ age + trt, data = dd, df = 1,
              cluster = dd$id, RandDist = "Gamma", recurrent = TRUE)
edD <- check_event_dependence(simulate_residuals(fitD, nsim = 0, seed = 1))
edD
plot(edD)

## ---------------------------------------------------------------------
## Part 3a. Real data: German breast cancer study (rstpm2::brcancer)
## ---------------------------------------------------------------------
data(brcancer, package = "rstpm2")
fitB <- stpm2(Surv(rectime, censrec == 1) ~ hormon + x1 + x4b + x5e,
              data = brcancer, df = 3)
dxB <- diagnose(fitB, nsim = NSIM, seed = 1)
dxB
plot(dxB, ask = FALSE)

## ---------------------------------------------------------------------
## Part 3b. Real data: chronic granulomatous disease (survival::cgd)
## ---------------------------------------------------------------------
## Recurrent serious infections, gamma frailty per patient
cgd2 <- survival::cgd
fitC <- stpm2(Surv(tstart, tstop, status) ~ treat + age + inherit + steroids,
              data = cgd2, df = 2, cluster = cgd2$id, RandDist = "Gamma",
              recurrent = TRUE)
dxC <- diagnose(fitC, nsim = 0, seed = 1)
dxC
check_baseline(dxC$residuals)
check_tvc(dxC$residuals)
influence_survres(dxC$residuals)

## ---------------------------------------------------------------------
## Which diagnostics were run where
## ---------------------------------------------------------------------
cover <- sort(unique(c(dx0$summary$diagnostic, planted$diagnostic,
                       dxF$summary$diagnostic, 6, 8, 15, dxR$summary$diagnostic)))
cat("Diagnostics exercised:", paste(cover, collapse = ", "), "\n")
stopifnot(all(1:17 %in% cover))
