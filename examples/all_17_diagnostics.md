simsurvdiag: all 17 diagnostics, step by step
================

- [How the functions fit together](#how-the-functions-fit-together)
- [1. A correct model on clean data](#1-a-correct-model-on-clean-data)
- [2. One planted problem at a time](#2-one-planted-problem-at-a-time)
  - [What the flagged plots look
    like](#what-the-flagged-plots-look-like)
- [3. Frailty and recurrent-event
  fits](#3-frailty-and-recurrent-event-fits)
  - [Shared frailty (patients within
    hospitals)](#shared-frailty-patients-within-hospitals)
  - [Recurrent events](#recurrent-events)
- [4. Real data](#4-real-data)
  - [German breast cancer study](#german-breast-cancer-study)
  - [Chronic granulomatous disease](#chronic-granulomatous-disease)
- [Summary](#summary)

This walkthrough runs every diagnostic in **simsurvdiag** on simulated
data, where we know what is right and wrong, and then on two real data
sets. Code, output and plots are shown together, so you can read it here
or run it yourself. The same code without the notes is in
[`inst/scripts/all_17_diagnostics.R`](../inst/scripts/all_17_diagnostics.R).

The plan:

1.  **A correct model on clean data.** Nothing should flag, apart from
    the odd chance result (about 1 test in 20 at level 0.05).
2.  **One planted problem at a time.** The diagnostic aimed at that
    problem should flag it.
3.  **Frailty and recurrent-event fits**, including the three
    diagnostics (6, 8, 15) that `diagnose()` leaves out for frailty
    fits.
4.  **Real data:** German breast cancer (`rstpm2::brcancer`) and
    recurrent infections in chronic granulomatous disease
    (`survival::cgd`).

It takes a few minutes to run. Lower `NSIM` to go faster.

## How the functions fit together

Every diagnostic works the same way: fit a model, simulate residuals
from it once with `simulate_residuals()`, and pass the result to any
diagnostic. `diagnose()` runs all that apply in one go.

``` r
fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)   # any rstpm2 fit
res <- simulate_residuals(fit, nsim = 99, seed = 1)               # once per model
diagnose(res, cluster = "hospital", time = "entry_date", coords = c("x", "y"))
plot(res)                                                         # residual page
```

| \#  | Diagnostic                    | Function                           | Needs                                |
|-----|-------------------------------|------------------------------------|--------------------------------------|
| 1   | Residual uniformity           | `test_uniformity(res)`             |                                      |
| 2   | Residual distribution         | `test_distribution(res)`           |                                      |
| 3   | Outliers                      | `test_outliers(res)`               |                                      |
| 4   | Survival calibration          | `calibrate_survival(res)`          | not for recurrent events             |
| 5   | Cumulative hazard calibration | `calibrate_cumhaz(res)`            |                                      |
| 6   | Baseline hazard               | `check_baseline(res)`              | refits the model                     |
| 7   | Functional form               | `check_functional_form(res)`       |                                      |
| 8   | Time-dependent effects        | `check_tvc(res)`                   | refits the model                     |
| 9   | Proportional hazards          | `test_ph(res)`                     |                                      |
| 10  | Frailty distribution          | `check_frailty(res)`               | a frailty model                      |
| 11  | Unexplained heterogeneity     | `test_heterogeneity(res, cluster)` | no frailty in the model              |
| 12  | Temporal autocorrelation      | `test_temporal(res, time)`         | a calendar-time column               |
| 13  | Spatial autocorrelation       | `test_spatial(res, coords)`        | coordinate columns                   |
| 14  | Cluster dependence            | `test_cluster(res, cluster)`       | a cluster column, or a frailty model |
| 15  | Influence                     | `influence_survres(res)`           | refits the model                     |
| 16  | Concordance                   | `concordance_index(res)`           | not for recurrent events             |
| 17  | Event dependence              | `check_event_dependence(res)`      | recurrent events                     |

Each result prints a table and has a `plot()` method. For frailty fits,
`diagnose()` leaves out 6, 8 and 15 because of the refits; call them
yourself.

``` r
library(simsurvdiag)   # also loads rstpm2 and survival
NSIM <- 99             # simulated data sets per model (each one refitted)

## small helpers used below
pval <- function(r) if (inherits(r, "error") || is.null(r$p.value)) NA_real_ else r$p.value[1]
flag <- function(p, level = 0.05) ifelse(is.na(p), "-", ifelse(p < level, "FLAG", "ok"))
try_run <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) e)
```

# 1. A correct model on clean data

`sim_cohort()` simulates 800 patients with a Weibull baseline, a linear
age effect and a treatment effect that is proportional over time.
Patients are spread over 20 hospitals, have an entry date and map
coordinates, but none of these affects survival. We fit the right model
and run everything.

``` r
d0   <- sim_cohort(800, seed = 1)
fit0 <- stpm2(Surv(time, status) ~ age + trt, data = d0, df = 3)
res0 <- simulate_residuals(fit0, nsim = NSIM, seed = 1)
dx0  <- diagnose(res0, cluster = "hospital", time = "entry_date", coords = c("x", "y"))
dx0
#> simsurvdiag: model diagnostics
#> 800 subjects, 393 events; 20 randomizations, 99 simulations with refit.
#> 
#>   #  Diagnostic                     p       Result Detail
#>   1  Residual uniformity            0.36    ok     
#>   2  Residual distribution          0.72    ok     
#>   3  Outliers                       0.99    ok     0 subject(s) flagged
#>   4  Survival calibration           0.10    ok     
#>   5  Cumulative hazard calibration  0.35    ok     
#>   6  Baseline hazard                0.97    ok     
#>   7  Functional form                0.53    ok     smallest p: age (0.53)
#>   8  Time-dependent effects         0.93    ok     smallest p: trt (0.88)
#>   9  Proportional hazards           0.88    ok     smallest p: trt (0.66)
#>  11  Unexplained heterogeneity      0.68    ok     
#>  12  Temporal autocorrelation       0.23    ok     
#>  13  Spatial autocorrelation        0.59    ok     
#>  14  Cluster dependence             0.68    ok     residual ICC 0.000
#>  15  Influential observations               check  20 influential subject(s)
#>  16  Concordance                            info   Harrell's C 0.635 (0.606-0.665)
#> 
#> 0 of 13 tests flagged at level 0.05.
#> Not run (not applicable to this model, no data given, or slow refits for frailty fits: run check_baseline(), check_tvc() and influence_survres() yourself): 10.
#> See x$results[["<number>"]] for details and plot() for the flagged diagnostics.
```

All 13 tests are ok. Influence (15) never gives a p-value: it lists
subjects whose removal moves the estimates most, and some always pass
the 4/n rule of thumb, so “check” here just means “have a look”.
Concordance (16) is information about discrimination, not a test of fit.

The residual page is the first plot to look at. On a correct model the
Cox–Snell line follows the diagonal inside its band, the residual
histogram is flat, and the martingale smooth stays around zero.

``` r
plot(res0)
```

![](all_17_diagnostics_files/clean-plot-1.png)<!-- -->

# 2. One planted problem at a time

Each data set below has one thing wrong with the same simple model
(`age + trt`, spline baseline with 3 df). For each, we run only the
diagnostic aimed at that problem.

Two extra simulators are needed. The first makes a baseline hazard that
is high early, falls, and then rises again, which a Weibull (df = 1)
cannot follow. The second plants five low-risk patients with events far
too early.

``` r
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

plant_outliers <- function(d, k = 5) {
  low <- order(d$age + 100 * d$trt)[seq_len(k)]   # lowest-risk patients
  d$time[low] <- 0.0005; d$status[low] <- 1
  attr(d, "planted") <- low
  d
}
```

``` r
problems <- list(
  list(no = 3,  what = "Outlying patients (5 planted)",
       data = plant_outliers(sim_cohort(800, seed = 3)),          run = function(r) test_outliers(r)),
  list(no = 4,  what = "Curved age effect -> survival calibration",
       data = sim_cohort(800, beta_age = 0.2, beta_age2 = 0.6, seed = 4), run = function(r) calibrate_survival(r)),
  list(no = 5,  what = "Curved age effect -> cum. hazard calibration",
       data = sim_cohort(800, beta_age = 0.2, beta_age2 = 0.6, seed = 4), run = function(r) calibrate_cumhaz(r)),
  list(no = 6,  what = "Bathtub baseline, model df = 1",
       data = sim_bathtub(800, seed = 6), df = 1,                 run = function(r) check_baseline(r)),
  list(no = 7,  what = "Curved age effect, modelled as linear",
       data = sim_cohort(800, beta_age = 0.2, beta_age2 = 0.6, seed = 7), run = function(r) check_functional_form(r)),
  list(no = 8,  what = "Treatment effect changes over time",
       data = sim_cohort(800, delta_trt = 0.8, seed = 8),         run = function(r) check_tvc(r)),
  list(no = 9,  what = "Non-proportional hazards for treatment",
       data = sim_cohort(800, delta_trt = 0.8, seed = 9),         run = function(r) test_ph(r)),
  list(no = 11, what = "Hospital frailty left out of the model",
       data = sim_cohort(800, frailty_var = 0.6, seed = 11),      run = function(r) test_heterogeneity(r, "hospital")),
  list(no = 12, what = "Calendar-time trend left out",
       data = sim_cohort(800, calendar_effect = 0.8, seed = 12),  run = function(r) test_temporal(r, "entry_date")),
  list(no = 13, what = "Spatial effect left out",
       data = sim_cohort(800, spatial_var = 0.8, seed = 13),      run = function(r) test_spatial(r, c("x", "y"))),
  list(no = 14, what = "Hospital frailty -> cluster dependence",
       data = sim_cohort(800, frailty_var = 0.6, seed = 11),      run = function(r) test_cluster(r, "hospital")),
  list(no = 15, what = "Outlying patients -> influence",
       data = plant_outliers(sim_cohort(800, seed = 3)),          run = function(r) influence_survres(r))
)
```

Now fit the simple model to each data set and run its diagnostic. For
comparison, `p_clean` is the same diagnostic’s p-value on the clean data
from part 1 (for the baseline check, on a correct df = 1 fit to the
clean data).

``` r
p_clean <- setNames(dx0$summary$p.value, dx0$summary$diagnostic)
fit0_df1 <- stpm2(Surv(time, status) ~ age + trt, data = d0, df = 1)
p_clean["6"] <- pval(check_baseline(simulate_residuals(fit0_df1, nsim = NSIM, seed = 1)))

planted_results <- list()
planted <- do.call(rbind, lapply(problems, function(pr) {
  dat <- pr$data
  fit <- eval(bquote(stpm2(Surv(time, status) ~ age + trt, data = dat,
                           df = .(if (is.null(pr$df)) 3 else pr$df))))
  res <- simulate_residuals(fit, nsim = NSIM, seed = 1)
  r <- try_run(pr$run(res))
  planted_results[[as.character(pr$no)]] <<- r
  result <- if (pr$no == 3) {
    top <- order(r$p_individual)[1:5]
    sprintf("%d of 5 planted are the 5 smallest p; %d flagged", sum(top %in% attr(dat, "planted")), nrow(r$extra))
  } else if (pr$no == 15) {
    top <- r$extra$id[order(-r$extra$LD)][1:5]
    sprintf("%d of 5 planted in top 5", sum(top %in% attr(dat, "planted")))
  } else flag(pval(r))
  data.frame(no = pr$no, planted_problem = pr$what,
             p_clean = format.pval(p_clean[as.character(pr$no)], digits = 2),
             p_planted = format.pval(pval(r), digits = 2), result = result)
}))
knitr::kable(planted, row.names = FALSE)
```

|  no | planted_problem                               | p_clean | p_planted | result                                         |
|----:|:----------------------------------------------|:--------|:----------|:-----------------------------------------------|
|   3 | Outlying patients (5 planted)                 | 0.99    | 0.99      | 5 of 5 planted are the 5 smallest p; 0 flagged |
|   4 | Curved age effect -\> survival calibration    | 0.1     | 2e-11     | FLAG                                           |
|   5 | Curved age effect -\> cum. hazard calibration | 0.35    | 2e-05     | FLAG                                           |
|   6 | Bathtub baseline, model df = 1                | 0.97    | \<2e-16   | FLAG                                           |
|   7 | Curved age effect, modelled as linear         | 0.53    | 1e-15     | FLAG                                           |
|   8 | Treatment effect changes over time            | 0.93    | 2e-15     | FLAG                                           |
|   9 | Non-proportional hazards for treatment        | 0.88    | 2.3e-11   | FLAG                                           |
|  11 | Hospital frailty left out of the model        | 0.68    | 0.01      | FLAG                                           |
|  12 | Calendar-time trend left out                  | 0.23    | 0.0018    | FLAG                                           |
|  13 | Spatial effect left out                       | 0.59    | 0.001     | FLAG                                           |
|  14 | Hospital frailty -\> cluster dependence       | 0.68    | 0.01      | FLAG                                           |
|  15 | Outlying patients -\> influence               | NA      | NA        | 5 of 5 planted in top 5                        |

Every problem is caught except the outliers, and the clean-data p-values
are all large. Some notes:

- **Outliers (3).** The five planted patients have the five smallest
  individual p-values, so the ranking points straight at them, but none
  survives the Bonferroni correction over 800 patients. The spline
  baseline also bends towards extreme event times (they set its boundary
  knots), which hides them further. Look at the ranking in
  `$p_individual`, not only at the flags.
- **Influence (15)** has no p-value, but the five planted patients are
  the five most influential.
- **Calibration (4, 5)** reacts to the curved age effect, because risk
  groups at both ends of age are mispredicted. Functional form (7) tells
  you which covariate is to blame.

## What the flagged plots look like

Functional form: the martingale smooth against age bends well outside
its band (red where the band excludes zero).

``` r
plot(planted_results[["7"]])
```

![](all_17_diagnostics_files/plot-form-1.png)<!-- -->

Proportional hazards: the scaled residual trend for treatment drifts
over time instead of staying flat.

``` r
plot(planted_results[["9"]])
```

![](all_17_diagnostics_files/plot-ph-1.png)<!-- -->

Baseline hazard: observed and expected events by time band. A Weibull
underestimates early events and the late rise.

``` r
plot(planted_results[["6"]])
```

![](all_17_diagnostics_files/plot-baseline-1.png)<!-- -->

Survival calibration: predicted against observed survival by risk group.

``` r
plot(planted_results[["4"]])
```

![](all_17_diagnostics_files/plot-calib-1.png)<!-- -->

Temporal and spatial autocorrelation: residuals against entry date, and
a correlogram of residuals by distance.

``` r
plot(planted_results[["12"]])
```

![](all_17_diagnostics_files/plot-temporal-1.png)<!-- -->

``` r
plot(planted_results[["13"]])
```

![](all_17_diagnostics_files/plot-spatial-1.png)<!-- -->

# 3. Frailty and recurrent-event fits

## Shared frailty (patients within hospitals)

This is the correct model for the hospital-frailty data from part 2. The
diagnostics should now be quiet, including frailty distribution (10) and
cluster dependence (14).

``` r
dF   <- sim_cohort(800, frailty_var = 0.6, seed = 11)
fitF <- stpm2(Surv(time, status) ~ age + trt, data = dF, df = 3,
              cluster = dF$hospital, RandDist = "Gamma")
resF <- simulate_residuals(fitF, nsim = 49, seed = 1)
dxF  <- diagnose(resF, time = "entry_date", coords = c("x", "y"))
dxF
#> simsurvdiag: model diagnostics
#> 800 subjects, 339 events; 20 randomizations, 49 simulations with refit.
#> 
#>   #  Diagnostic                     p       Result Detail
#>   1  Residual uniformity            0.11    ok     
#>   2  Residual distribution          0.95    ok     
#>   3  Outliers                       1.00    ok     0 subject(s) flagged
#>   4  Survival calibration           0.38    ok     
#>   5  Cumulative hazard calibration  0.80    ok     
#>   7  Functional form                0.51    ok     smallest p: age (0.51)
#>   9  Proportional hazards           0.94    ok     smallest p: trt (0.78)
#>  10  Frailty distribution           0.61    ok     AIC prefers Gamma
#>  12  Temporal autocorrelation       0.15    ok     
#>  13  Spatial autocorrelation        0.26    ok     
#>  14  Cluster dependence             1.00    ok     residual ICC 0.000
#>  16  Concordance                            info   Harrell's C 0.601 (0.569-0.632)
#> 
#> 0 of 11 tests flagged at level 0.05.
#> Not run (not applicable to this model, no data given, or slow refits for frailty fits: run check_baseline(), check_tvc() and influence_survres() yourself): 6, 8, 11, 15.
#> See x$results[["<number>"]] for details and plot() for the flagged diagnostics.
```

`diagnose()` skips baseline hazard (6), time-dependent effects (8) and
influence (15) for frailty fits, because they need many refits. Run them
yourself:

``` r
check_baseline(resF)
#> Baseline hazard specification (diagnostic 6)
#>          band observed expected ratio p.value
#>     (0, 1.09]       57     53.9 1.060   0.633
#>  (1.09, 1.96]       56     58.1 0.963   0.844
#>  (1.96, 3.07]       57     64.4 0.885   0.383
#>  (3.07, 4.38]       56     55.7 1.010   0.947
#>  (4.38, 5.93]       56     46.2 1.210   0.161
#>   (5.93, Inf]       57     60.7 0.940   0.700
#> Combined p-value: 0.639
#> Observed vs expected events by time band; chi-square 3.40 on 5 df.
#> Lowest AIC: df = 4 (fitted: df = 3); see $extra for the AIC/BIC table.
check_tvc(resF)
#> Time-varying effects (diagnostic 8)
#>  term df       LR p.value note
#>   age  1 1.61e-09   1.000     
#>   trt  1 3.68e-02   0.848     
#> Combined p-value: 0.998
#> Likelihood ratio tests of tvc = 1 df against the fitted model.
infF <- influence_survres(resF)
infF
#> Influential clusters (diagnostic 15)
#>  id events   cook flagged theta_ratio largest_change in_SE
#>  14     29 0.3560    TRUE       1.010            trt 0.657
#>   1     10 0.1690   FALSE       0.967            trt 0.411
#>  17     28 0.1460   FALSE       1.030            trt 0.420
#>  20     23 0.1050   FALSE       0.964            trt 0.430
#>   7     14 0.0801   FALSE       1.050            trt 0.300
#>   8     23 0.0741   FALSE       0.984            age 0.275
#>  19     20 0.0681   FALSE       1.000            age 0.355
#>  15     12 0.0660   FALSE       0.931            trt 0.271
#>   6     14 0.0494   FALSE       1.040            age 0.236
#>   4     12 0.0489   FALSE       1.050            trt 0.299
#> Each of 20 clusters left out and the model refitted. 1 with Cook's distance above 0.2 (4/G).
#> theta_ratio: frailty variance without the cluster / with it. in_SE: largest coefficient change, in standard errors.
#> Full table in $extra.
```

For frailty fits, influence leaves out one whole cluster at a time and
reports Cook’s distance, the change in frailty variance (`theta_ratio`)
and the largest coefficient change in standard errors.

``` r
plot(infF)
```

![](all_17_diagnostics_files/frailty-influence-1.png)<!-- -->

**Wrong frailty distribution.** Here the truth is a lognormal frailty
with 40 hospitals and we fit a gamma frailty.

``` r
dln   <- sim_cohort(800, frailty_var = 1.2, frailty_dist = "lognormal", n_hospital = 40, seed = 10)
fitLN <- stpm2(Surv(time, status) ~ age + trt, data = dln, df = 3,
               cluster = dln$hospital, RandDist = "Gamma")
check_frailty(simulate_residuals(fitLN, nsim = 0, seed = 1))
#> Frailty distribution adequacy (diagnostic 10)
#>                               test statistic p.value
#>  EB frailties vs simulated (Gamma)   0.00351    0.42
#> Combined p-value: 0.42
#> 40 clusters, 99 simulated data sets. AIC: Gamma 2083.0, LogN 2078.7.
```

The test does not flag: with 40 clusters there is little information
about the shape of the frailty distribution. The AIC comparison printed
with it does prefer the right one (lognormal), so look at both.

## Recurrent events

`sim_recurrent()` gives several events per patient with a gamma frailty.
The correct model has `recurrent = TRUE` and a frailty per patient.
Event dependence (17) should be ok.

``` r
dr   <- sim_recurrent(300, frailty_var = 0.5, seed = 17)
fitR <- stpm2(Surv(start, stop, event) ~ age + trt, data = dr, df = 3,
              cluster = dr$id, RandDist = "Gamma", recurrent = TRUE)
dxR  <- diagnose(fitR, nsim = 0, seed = 1)
dxR
#> simsurvdiag: model diagnostics
#> Recurrent events: 300 subjects, 889 intervals, 589 events; 20 randomizations, 0 simulations.
#> 
#>   #  Diagnostic                     p       Result Detail
#>   1  Residual uniformity            0.99    ok     
#>   2  Residual distribution          0.74    ok     
#>   3  Outliers                       1.00    ok     0 subject(s) flagged
#>   5  Cumulative hazard calibration  0.25    ok     
#>   7  Functional form                0.58    ok     smallest p: age (0.58)
#>   9  Proportional hazards           0.44    ok     smallest p: trt (0.2)
#>  10  Frailty distribution           0.59    ok     AIC prefers LogN
#>  14  Cluster dependence             1.00    ok     residual ICC 0.000
#>  17  Event dependence               0.40    ok     
#> 
#> 0 of 9 tests flagged at level 0.05.
#> Not run (not applicable to this model, no data given, or slow refits for frailty fits: run check_baseline(), check_tvc() and influence_survres() yourself): 4, 6, 8, 11, 12, 13, 15, 16.
#> See x$results[["<number>"]] for details and plot() for the flagged diagnostics.
```

**Planted event dependence.** In this simulation each of the first two
events raises the hazard of the next one by a factor of exp(0.5), which
the frailty model does not allow for.

``` r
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
dd   <- sim_dependent(300, seed = 18)
fitD <- stpm2(Surv(start, stop, event) ~ age + trt, data = dd, df = 1,
              cluster = dd$id, RandDist = "Gamma", recurrent = TRUE)
edD  <- check_event_dependence(simulate_residuals(fitD, nsim = 0, seed = 1))
edD
#> Event dependence (recurrent events)
#>                                            test p.value
#>  Median trend vs log(1 + time since last event)      NA
#>       Median trend vs number of previous events 0.00147
#> Combined p-value: 0.00147
#> Rows run from event to event, so every interval starts at a previous event; time since the last event is then the interval itself and only the number of previous events is tested.
```

Flagged. In the plot, the median residual dips below its band after the
first few events: there, events come sooner than the model expects.

``` r
plot(edD)
```

![](all_17_diagnostics_files/recurrent-dep-plot-1.png)<!-- -->

# 4. Real data

## German breast cancer study

`rstpm2::brcancer`: 686 women, recurrence-free survival, with hormonal
therapy (`hormon`), age (`x1`), tumour grade 2–3 (`x4b`) and a
transformed number of positive nodes (`x5e`).

``` r
data(brcancer, package = "rstpm2")
fitB <- stpm2(Surv(rectime, censrec == 1) ~ hormon + x1 + x4b + x5e,
              data = brcancer, df = 3)
dxB <- diagnose(fitB, nsim = NSIM, seed = 1)
dxB
#> simsurvdiag: model diagnostics
#> 686 subjects, 299 events; 20 randomizations, 99 simulations with refit.
#> 
#>   #  Diagnostic                     p       Result Detail
#>   1  Residual uniformity            0.2778  ok     
#>   2  Residual distribution          0.8090  ok     
#>   3  Outliers                       0.9933  ok     0 subject(s) flagged
#>   4  Survival calibration           0.7866  ok     
#>   5  Cumulative hazard calibration  0.1109  ok     
#>   6  Baseline hazard                0.5990  ok     
#>   7  Functional form                <1e-04  FLAG   smallest p: x1 (1.5e-05)
#>   8  Time-dependent effects         0.0057  FLAG   smallest p: x4b (0.0019)
#>   9  Proportional hazards           0.0013  FLAG   smallest p: GLOBAL (0.0013)
#>  11  Unexplained heterogeneity      0.0524  ok     
#>  15  Influential observations               check  18 influential subject(s)
#>  16  Concordance                            info   Harrell's C 0.665 (0.633-0.696)
#> 
#> 3 of 10 tests flagged at level 0.05.
#> Not run (not applicable to this model, no data given, or slow refits for frailty fits: run check_baseline(), check_tvc() and influence_survres() yourself): 10, 12, 13, 14.
#> See x$results[["<number>"]] for details and plot() for the flagged diagnostics.
```

Three flags, and they agree with what is known about these data: age has
a non-linear effect (functional form, 7), and the grade effect is not
proportional (8 and 9). The plots:

``` r
plot(dxB$results[["7"]])
```

![](all_17_diagnostics_files/brcancer-plots-1.png)<!-- -->

``` r
plot(dxB$results[["9"]])
```

![](all_17_diagnostics_files/brcancer-plots-2.png)<!-- -->

A model with a spline for age and a time-varying grade effect would be
the next step.

## Chronic granulomatous disease

`survival::cgd`: 128 patients in a trial of gamma interferon, with
repeated serious infections. A gamma frailty per patient, treatment,
age, inheritance pattern and steroid use.

``` r
cgd2 <- survival::cgd
fitC <- stpm2(Surv(tstart, tstop, status) ~ treat + age + inherit + steroids,
              data = cgd2, df = 2, cluster = cgd2$id, RandDist = "Gamma",
              recurrent = TRUE)
dxC <- diagnose(fitC, nsim = 0, seed = 1)
dxC
#> simsurvdiag: model diagnostics
#> Recurrent events: 128 subjects, 203 intervals, 76 events; 20 randomizations, 0 simulations.
#> 
#>   #  Diagnostic                     p       Result Detail
#>   1  Residual uniformity            0.747   ok     
#>   2  Residual distribution          0.887   ok     
#>   3  Outliers                       0.997   ok     0 subject(s) flagged
#>   5  Cumulative hazard calibration  0.020   FLAG   
#>   7  Functional form                0.098   ok     smallest p: age (0.098)
#>   9  Proportional hazards           0.824   ok     smallest p: treatrIFN-g (0.34)
#>  10  Frailty distribution           0.610   ok     AIC prefers Gamma
#>  14  Cluster dependence             0.998   ok     residual ICC 0.000
#>  17  Event dependence               0.900   ok     
#> 
#> 1 of 9 tests flagged at level 0.05.
#> Not run (not applicable to this model, no data given, or slow refits for frailty fits: run check_baseline(), check_tvc() and influence_survres() yourself): 4, 6, 8, 11, 12, 13, 15, 16.
#> See x$results[["<number>"]] for details and plot() for the flagged diagnostics.
```

Only cumulative hazard calibration flags, and only just (p = 0.02). The
diagnostics that need refits:

``` r
check_baseline(dxC$residuals)
#> Baseline hazard specification (diagnostic 6)
#>        band observed expected ratio p.value
#>     (0, 65]       14    10.90 1.280   0.360
#>   (65, 146]       13    16.40 0.792   0.460
#>  (146, 206]       11    15.60 0.704   0.309
#>  (206, 253]       13    12.40 1.050   0.776
#>  (253, 293]       12     9.44 1.270   0.411
#>  (293, Inf]       13    11.20 1.160   0.548
#> Combined p-value: 0.554
#> Observed vs expected events by time band; chi-square 3.97 on 5 df.
#> Lowest AIC: df = 3 (fitted: df = 2); see $extra for the AIC/BIC table.
check_tvc(dxC$residuals)
#> Time-varying effects (diagnostic 8)
#>      term df     LR p.value note
#>     treat  1 3.1900  0.0741     
#>       age  1 0.0354  0.8510     
#>   inherit  1 0.5720  0.4490     
#>  steroids  1 0.1490  0.7000     
#> Combined p-value: 0.374
#> Likelihood ratio tests of tvc = 1 df against the fitted model.
infC <- influence_survres(dxC$residuals)
infC
#> Influential clusters (diagnostic 15)
#>   id events   cook flagged theta_ratio   largest_change in_SE
#>   57      3 0.7220    TRUE       0.968         steroids 1.550
#>   15      3 0.0878    TRUE       0.921      treatrIFN-g 0.442
#>    2      7 0.0823    TRUE       0.774 inheritautosomal 0.494
#>   14      5 0.0539    TRUE       0.959              age 0.340
#>  119      3 0.0498    TRUE       0.957 inheritautosomal 0.344
#>   52      3 0.0492    TRUE       0.902              age 0.310
#>   36      2 0.0383    TRUE       0.943      treatrIFN-g 0.336
#>   49      2 0.0354    TRUE       0.953      treatrIFN-g 0.319
#>   41      2 0.0350    TRUE       0.980      treatrIFN-g 0.298
#>   53      4 0.0243   FALSE       0.981      treatrIFN-g 0.180
#> Each of 30 clusters left out and the model refitted. 9 with Cook's distance above 0.0312 (4/G).
#> theta_ratio: frailty variance without the cluster / with it. in_SE: largest coefficient change, in standard errors.
#> 98 clusters with fewest events not refitted (max_clusters = 30).
#> Full table in $extra.
```

The baseline check prefers df = 3 to the fitted df = 2 by AIC, though
the observed and expected events agree (p = 0.55). Patient 57 stands out
as influential, mainly through the steroid effect (few patients used
steroids).

``` r
plot(infC)
```

![](all_17_diagnostics_files/cgd-influence-1.png)<!-- -->

# Summary

``` r
cover <- sort(unique(c(dx0$summary$diagnostic, planted$no, dxF$summary$diagnostic,
                       6, 8, 15, dxR$summary$diagnostic)))
cat("Diagnostics run:", paste(cover, collapse = ", "), "\n")
#> Diagnostics run: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17
```

- On correct models, nothing flagged.
- Every planted problem was caught by the diagnostic aimed at it,
  except: outliers (3), where the planted patients ranked first but did
  not pass the Bonferroni cut, and frailty distribution (10), which has
  little power with 40 clusters.
- On real data, the known problems in the breast cancer data were found.
