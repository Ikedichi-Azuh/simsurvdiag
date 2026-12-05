## Regenerates the README figures and the GitHub social preview.
## Run from the package root: Rscript data-raw/make-figures.R
suppressMessages({
  library(rstpm2)
  if (requireNamespace("devtools", quietly = TRUE)) devtools::load_all(quiet = TRUE) else library(simsurvdiag)
})
set.seed(2026)
data(heart, package = "survival")

## 1. heart with group variables
fit_g <- stpm2(Surv(start, stop, event) ~ age + year + surgery + transplant, data = heart, df = 3)
res_g <- simulate_residuals(fit_g, id = "id", nsim = 0)
png("man/figures/heart-groups.png", 1100, 850, res = 110)
plot(res_g)
dev.off()

## 2. heart without group variables
fit_n <- stpm2(Surv(start, stop, event) ~ age + year, data = heart, df = 3)
res_n <- simulate_residuals(fit_n, id = "id", nsim = 0)
png("man/figures/heart-no-groups.png", 1100, 850, res = 110)
plot(res_n)
dev.off()

## 3. calibration of a misspecified model (missed non-PH effect, quadratic age)
d <- sim_cohort(1000, beta_age2 = 0.5, delta_trt = -0.6, seed = 2)
fit_m <- stpm2(Surv(time, status) ~ age + trt, data = d, df = 3)
res_m <- simulate_residuals(fit_m, nsim = 0)
png("man/figures/calibration.png", 1300, 450, res = 110)
plot(calibrate_survival(res_m))
dev.off()

## 4. social preview, 1280 x 640
png("man/figures/social-preview.png", 1280, 640, res = 120)
layout(matrix(c(1, 1, 1, 2, 3, 4), nrow = 2, byrow = TRUE), heights = c(1, 4))
par(mar = c(0, 0, 0, 0))
plot.new()
text(0.5, 0.62, "simsurvdiag", cex = 2.6, font = 2)
text(0.5, 0.18, "Simulation-based residual diagnostics for censored survival models",
     cex = 1.1, col = "grey30")
par(mar = c(4, 4, 2.5, 1))
plot(res_g, which = "km")
plot(res_g, which = "coxsnell")
plot(res_g, which = "residuals")
dev.off()
