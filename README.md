# simsurvdiag

Simulation-based residual diagnostics for censored time-to-event models.
Works with Royston–Parmar flexible parametric models fitted with
`rstpm2::stpm2()` and `rstpm2::pstpm2()` (including frailty and recurrent-event
fits), parametric and spline models from `flexsurv::flexsurvreg()` and
`flexsurv::flexsurvspline()`, and Cox models from `survival::coxph()`. All model
access goes through a few generics (`sd_predict()`, `sd_simulate()`,
`sd_refit()`, `sd_response()`, `sd_data()`), so other model classes can be added.

## Idea

Each subject gets a randomized survival probability residual: `u = F(t)` for
an event, and a uniform draw from `(F(c), 1)` for a subject censored at `c`.
Under a correctly specified model with independent censoring, `u` is exactly
uniform, whatever the covariates. Tests are calibrated by a parametric
bootstrap: data are simulated from the fitted model, the model is refitted,
and the same statistic is recomputed.

## Usage

```r
library(rstpm2)
library(simsurvdiag)

data(heart, package = "survival")
fit <- stpm2(Surv(start, stop, event) ~ age + year + surgery + transplant,
             data = heart, df = 3)

# id is needed when subjects have several rows (time-varying covariates)
res <- simulate_residuals(fit, id = "id")

# everything that applies, with a one-page summary
dx <- diagnose(res)
dx
plot(dx)   # default residual page plus the plot of each flagged diagnostic

# or one diagnostic at a time

plot(res)               # KM vs model, KM by group (Simon-Makuch if time-varying), Cox-Snell
test_uniformity(res)    # diagnostic 1
test_distribution(res)  # diagnostic 2
test_outliers(res)      # diagnostic 3
plot(calibrate_survival(res))  # diagnostic 4
plot(calibrate_cumhaz(res))    # diagnostic 5
concordance_index(res)  # diagnostic 16
plot(check_baseline(res))        # diagnostic 6
plot(check_functional_form(res)) # diagnostic 7
plot(check_tvc(res))             # diagnostic 8
plot(test_ph(res))               # diagnostic 9
plot(influence_survres(res))     # diagnostic 15

# clustered and correlated data
test_cluster(res, "hospital")         # diagnostic 14
test_heterogeneity(res, "hospital")   # diagnostic 11 (omit cluster for an individual frailty LRT)
plot(test_temporal(res, "entry_date"))  # diagnostic 12
plot(test_spatial(res, c("x", "y")))    # diagnostic 13
# for a frailty fit: stpm2(..., cluster = d$hospital, RandDist = "Gamma")
plot(check_frailty(res_frailty))      # diagnostic 10
```

`plot(res)` picks its page from the model. With categorical covariates it
draws the overall Kaplan–Meier with the model curve, Kaplan–Meier by each
group, and the Cox–Snell plot. Without them it draws the overall
Kaplan–Meier with the model curve, the Cox–Snell plot, a Cox–Snell histogram
against the Exp(1) density, and martingale residuals against the linear
predictor (a smooth with a 95% simultaneous band that should stay at 0;
`plot(res, covariate = "age")` plots them against a covariate to check its
functional form). The DHARMa-style quantile plot is still available with
`which = "quantiles"`.

For recurrent events recorded on a fixed grid (for example one row per
hour), each event is placed at random within its row, since its exact time
is unknown. Treating it as happening at the end of the row bends the
Cox–Snell plot upwards even when the model is right.

## Examples

Figures are produced by [`data-raw/make-figures.R`](data-raw/make-figures.R).

**With group variables.** Overall Kaplan–Meier against the model, Kaplan–Meier
by each group (Simon–Makuch for transplant, which changes during follow-up),
and the Cox–Snell plot:

```r
fit <- stpm2(Surv(start, stop, event) ~ age + year + surgery + transplant, data = heart, df = 3)
plot(simulate_residuals(fit, id = "id"))
```

<img src="man/figures/heart-groups.png" width="620" alt="Diagnostic page for the heart data with group variables">

**Without group variables.** Overall Kaplan–Meier against the model, Cox–Snell
plot, Cox–Snell histogram against the Exp(1) density, and randomized residuals
against fitted values:

```r
fit <- stpm2(Surv(start, stop, event) ~ age + year, data = heart, df = 3)
plot(simulate_residuals(fit, id = "id"))
```

<img src="man/figures/heart-no-groups.png" width="620" alt="Diagnostic page for the heart data without group variables">

**Calibration of a misspecified model.** Simulated data with a non-proportional
treatment effect and a quadratic age effect, fitted with linear age and
proportional hazards:

```r
d <- sim_cohort(1000, beta_age2 = 0.5, delta_trt = -0.6, seed = 2)
fit <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
plot(calibrate_survival(simulate_residuals(fit)))
```

![Calibration curves at three horizons for a misspecified model](man/figures/calibration.png)

## Recurrent events

Models for recurrent events on the calendar timescale, such as
`stpm2(Surv(start, stop, event) ~ ..., cluster = "id", RandDist = "LogN", recurrent = TRUE)`,
are supported. Each interval between events gets its own residual: the
probability of the next event given the subject's history, which updates the
estimate of their frailty (closed form for a gamma frailty, Gauss-Hermite
integration for a lognormal one). Under a correct model these residuals are
independent and uniform, so the same tests apply. Simulations draw a frailty
per subject, generate whole event histories over each subject's observed
follow-up and refit the model.

```r
data(bladder2, package = "survival")
fit <- stpm2(Surv(start, stop, event) ~ rx + number + size, data = bladder2,
             df = 3, cluster = "id", RandDist = "LogN", recurrent = TRUE)
res <- simulate_residuals(fit)
plot(res)       # observed vs expected mean number of events, Cox-Snell plots
diagnose(res)
```

For a recurrent-event model without a frailty, pass `id`; `diagnose()` then
uses the subject as the cluster, so diagnostics 11 and 14 test whether a
subject frailty is needed. Survival calibration (4) and concordance (16)
assume one event per subject and are skipped.

## Other model types

The same calls work for flexsurv and Cox fits:

```r
library(flexsurv)
fw <- flexsurvreg(Surv(time, status) ~ age + trt, data = d, dist = "weibull")
diagnose(fw)                      # check_baseline() compares baseline distributions by AIC

fc <- coxph(Surv(time, status) ~ age + trt, data = d)
diagnose(fc)                      # test_ph() reproduces cox.zph()
```

What differs by model type:

| | stpm2 | flexsurv | coxph |
| --- | --- | --- | --- |
| Residuals, calibration, concordance, plots | yes | yes | yes (Breslow baseline) |
| Baseline check | AIC by spline df | AIC by df (splines) or by distribution | observed/expected only |
| Time-varying effects (`check_tvc()`) | yes | use `test_ph()` | use `test_ph()` |
| Frailty and recurrent `recurrent = TRUE` fits | yes | no | no frailty; counting-process data with `id` |
| Influence | score approximation; refits for frailty | score approximation | score residuals |

Stratified Cox models and Cox models with `frailty()` or `tt()` terms are not
supported yet. The data used for the fit must still exist under the same
name, because flexsurv and coxph objects do not store it.

## Vignette

`vignette("simsurvdiag")` works through a full analysis on simulated data:
a misspecified model, the diagnostics that catch each problem, how to read
every plot (including the semivariogram), and the fixed model. Install with
`build_vignettes = TRUE` to get it.

## Worked example

[**All 17 diagnostics, step by step**](examples/all_17_diagnostics.ipynb)
(notebook; also as [Markdown](examples/all_17_diagnostics.md) and as
[R Markdown](examples/all_17_diagnostics.Rmd) to run yourself) runs
every diagnostic on simulated data (correct models and planted problems),
on frailty and recurrent-event fits, and on two real data sets, with the
code, output and plots together.

## Status

| # | Diagnostic | Function |
| --- | --- | --- |
| 1 | Residual uniformity | `test_uniformity()` |
| 2 | Residual distribution | `test_distribution()` |
| 3 | Outlier detection | `test_outliers()` |
| 4 | Survival probability calibration | `calibrate_survival()` |
| 5 | Cumulative hazard calibration | `calibrate_cumhaz()` |
| 6 | Baseline hazard specification | `check_baseline()` |
| 7 | Functional form of covariates | `check_functional_form()` |
| 8 | Time-dependent covariate effects | `check_tvc()` |
| 9 | Proportional hazards | `test_ph()` |
| 10 | Frailty distribution adequacy | `check_frailty()` |
| 11 | Unexplained heterogeneity | `test_heterogeneity()` |
| 12 | Temporal autocorrelation | `test_temporal()` |
| 13 | Spatial autocorrelation | `test_spatial()` |
| 14 | Cluster-level dependence | `test_cluster()` |
| 15 | Influential observations | `influence_survres()` |
| 16 | Harrell's and Uno's C | `concordance_index()` |
| 17 | Event dependence (recurrent events) | `check_event_dependence()` |

All 17 are done. Also available:

| Feature | Function |
| --- | --- |
| Run all diagnostics at once | `diagnose()` |
| KM / Simon–Makuch / Cox–Snell and martingale plots | `plot()`, `plot_km()`, `plot_martingale()` |
| Recurrent events | `recurrent = TRUE` in `stpm2()` |
| flexsurv and coxph models | same functions |

## Installation

Needs R >= 4.1 and rstpm2.

```r
remotes::install_github("Ikedichi-Azuh/simsurvdiag", build_vignettes = TRUE)
```
