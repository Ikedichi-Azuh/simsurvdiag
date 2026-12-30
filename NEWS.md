# simsurvdiag 0.1.1

* Survival calibration plots use square panels.
* The event-dependence plot uses the full width when only the number of
  previous events can be tested.
* Worked example in `examples/` as a notebook, Markdown and R Markdown.

# simsurvdiag 0.1.0

* First release with real maintainer details. Examples on every help page,
  this NEWS file, and an updated vignette with a recurrent hourly-data
  example and the flexsurv and Cox adapters.

# simsurvdiag 0.0.13

* Works with `flexsurv::flexsurvreg()` and `flexsurv::flexsurvspline()` fits
  and with `survival::coxph()` fits, as well as rstpm2. `check_baseline()`
  compares baseline distributions (flexsurv) or reports the observed/expected
  check only (Cox). `test_ph()` reproduces `cox.zph()` for Cox fits.
* Structural diagnostics read models through one internal layer
  (coefficients, covariance, formula, likelihood, refits).

# simsurvdiag 0.0.12

* `influence_survres()` works for frailty fits: each cluster is left out and
  the model refitted; reports Cook's distance, coefficient changes in
  standard errors and the change in frailty variance.
* Frailty refits start from the fitted frailty variance, which avoids
  rstpm2's coxph-based starting values failing on some data sets.
* `parallel = TRUE` or a number of workers runs refits in parallel in
  `simulate_residuals()` and `influence_survres()`.

# simsurvdiag 0.0.11

* `calibrate_cumhaz()`: risk groups hold equal shares of the expected
  events, so no cell has a tiny expected count (false alarms on hourly
  data).

# simsurvdiag 0.0.10

* `print()` of `diagnose()` results prints one line per diagnostic.

# simsurvdiag 0.0.9

* Small-sample F correction for the clustered functional form test.

# simsurvdiag 0.0.8

* Functional form, proportional hazards, baseline and time-varying effect
  checks run on frailty and recurrent-event fits.
* `test_ph()` uses far less memory on long data and reports terms that
  cannot be tested (the same for everyone at risk at each time).
* `calibrate_cumhaz()` degrees of freedom corrected for models with many
  terms.

# simsurvdiag 0.0.7

* Robust (Lawless-Nadeau) band on the mean cumulative function panel.

# simsurvdiag 0.0.6

* Plot legends no longer sit on top of the points.

# simsurvdiag 0.0.5

* The residual panel of `plot()` shows martingale residuals against the
  linear predictor (or a covariate) with a smooth and a simultaneous band.
  The quantile plot is still available with `which = "quantiles"`.
* Recurrent events recorded on a fixed grid (e.g. hourly rows): each event
  is placed at random within its row (`interval` argument of
  `simulate_residuals()`), which removes a spurious upward bend in the
  Cox-Snell plot.

# simsurvdiag 0.0.4

* `plot()` on test results without a plot of their own gives a message
  instead of an error. Faster banded plots and temporal test on large data.

# simsurvdiag 0.0.3

* `check_event_dependence()` (diagnostic 17) for recurrent-event fits.

# simsurvdiag 0.0.1

* First version: diagnostics 1-16, `diagnose()`, the vignette, recurrent
  events and frailty fits for rstpm2 models.
