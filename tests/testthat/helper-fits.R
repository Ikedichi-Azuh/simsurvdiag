suppressPackageStartupMessages(library(rstpm2))
fit_correct <- function(n = 600, seed = 1, ...) {
  d <- sim_cohort(n, seed = seed, ...)
  list(data = d, fit = rstpm2::stpm2(Surv(time, status) ~ age + trt, data = d, df = 3))
}
