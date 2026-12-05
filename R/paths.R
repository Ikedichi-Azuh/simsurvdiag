## Subject-level aggregation and path simulation for counting-process data.

resolve_id <- function(id, dat, n) {
  if (is.null(id)) return(seq_len(n))
  if (is.character(id) && length(id) == 1) {
    if (!id %in% names(dat)) stop("`id` column '", id, "' is not in the fitting data.", call. = FALSE)
    id <- dat[[id]]
  }
  if (length(id) != n) stop("`id` must have one value per row of the fitting data.", call. = FALSE)
  id
}

## Collapse row-level residual quantities to one value per subject. A
## subject's conditional cumulative hazard over its follow-up is the sum over
## its rows of H(stop | x_k) - H(start | x_k).
aggregate_subjects <- function(core, resp, idv) {
  rs <- row_order(idv, resp)
  cs <- as.numeric(tapply(core$cs, factor(rs$sidx, levels = seq_len(rs$ns)), sum))
  status <- resp$status[rs$last]
  mart <- status - cs
  dev <- sign(mart) * sqrt(-2 * (mart + ifelse(status == 1, log(pmax(status - mart, 1e-300)), 0)))
  list(Fc = 1 - exp(-cs), cs = cs, mart = mart, dev = dev, risk = core$risk[rs$first],
       first_row = rs$first,
       response = data.frame(t0 = resp$t0[rs$first], time = resp$time[rs$last], status = status))
}

## Subject index per row (subjects in order of first appearance), rows
## ordered by subject then entry, and each subject's first and last row.
row_order <- function(idv, resp) {
  subj <- unique(idv)
  sidx <- match(idv, subj)
  ord <- order(sidx, resp$t0)
  list(ns = length(subj), sidx = sidx, ord = ord,
       first = ord[!duplicated(sidx[ord])], last = ord[!duplicated(sidx[ord], fromLast = TRUE)])
}

## Tabulate log H(t | x_row) on a log-time grid for every row.
logH_grid <- function(fit, dat, resp, grid_size = 200) {
  rng <- range(resp$time[resp$time > 0])
  lg <- seq(log(rng[1]) - 2, log(rng[2]) + 1, length.out = grid_size)
  n <- nrow(dat)
  nd <- dat[rep(seq_len(n), each = grid_size), , drop = FALSE]
  H <- sd_predict(fit, nd, times = exp(rep(lg, n)), type = "cumhaz")
  list(lg = lg, logH = matrix(log(pmax(H, 1e-300)), nrow = n, byrow = TRUE))
}

## Cumulative hazard from the grid by interpolation (log-log linear).
grid_H <- function(grid, rows, t) {
  out <- numeric(length(rows))
  pos <- t > 0
  if (!any(pos)) return(out)
  lg <- grid$lg
  g <- length(lg)
  x <- log(t[pos])
  j <- pmin(pmax(findInterval(x, lg), 1), g - 1)
  r <- rows[pos]
  y0 <- grid$logH[cbind(r, j)]
  y1 <- grid$logH[cbind(r, j + 1)]
  out[pos] <- exp(y0 + (y1 - y0) * (x - lg[j]) / (lg[j + 1] - lg[j]))
  out
}

## Simulate one data set that follows every subject's observed covariate path.
## Each subject draws a total hazard budget E = -log(U) / z (z = frailty).
## Walking through its rows in time order, the event falls in the first row
## whose accumulated conditional hazard exceeds E; after the last observed row
## the last covariate values are carried forward. Observed time is the minimum
## of the event time and the subject's censoring time `C`.
simulate_paths <- function(fit, dat, resp, idv, grid, C) {
  rs <- row_order(idv, resp)
  ns <- rs$ns
  sidx <- rs$sidx
  ord <- rs$ord
  z <- rep(1, ns)
  fp <- frailty_par(fit)
  if (!is.null(fp)) {
    cl <- factor(fp$cluster)
    zk <- switch(fp$dist,
                 Gamma = stats::rgamma(nlevels(cl), shape = 1 / fp$theta, rate = 1 / fp$theta),
                 LogN = exp(stats::rnorm(nlevels(cl), 0, sqrt(fp$theta))))
    z <- zk[as.integer(cl)][rs$first]
  }
  E <- -log(stats::runif(ns)) / z
  ## per-row hazard increments; the last row of each subject is open-ended
  Hs <- grid_H(grid, seq_len(nrow(dat)), resp$t0)
  He <- grid_H(grid, seq_len(nrow(dat)), resp$time)
  last_row <- !duplicated(sidx[ord], fromLast = TRUE)
  dH <- (He - Hs)[ord]
  dH[last_row] <- Inf
  cum_before <- stats::ave(dH, sidx[ord], FUN = function(x) c(0, cumsum(x)[-length(x)]))
  hit <- cum_before < E[sidx[ord]] & cum_before + dH >= E[sidx[ord]]
  ev_row <- ord[hit]                       # one row per subject, in subject order
  ev_sub <- sidx[ev_row]
  target <- Hs[ev_row] + E[ev_sub] - cum_before[hit]
  Tsub <- numeric(ns)
  Tsub[ev_sub] <- exp(invert_rows(grid$logH[ev_row, , drop = FALSE], grid$lg, log(pmax(target, 1e-300))))
  Tsub[ev_sub] <- pmax(Tsub[ev_sub], resp$t0[ev_row] + 1e-8)
  obs <- pmin(Tsub, C)
  st <- as.numeric(Tsub <= C)
  ## rebuild rows: keep rows starting before the observed time, cut the last
  keep <- resp$t0 < obs[sidx]
  rows <- which(keep)
  rows <- rows[order(sidx[rows], resp$t0[rows])]
  last_keep <- !duplicated(sidx[rows], fromLast = TRUE)
  new_time <- pmin(resp$time[rows], obs[sidx[rows]])
  new_time[last_keep] <- obs[sidx[rows]][last_keep]
  new_status <- ifelse(last_keep, st[sidx[rows]], 0)
  response <- data.frame(t0 = resp$t0[rows], time = new_time, status = new_status)
  nd <- dat[rows, , drop = FALSE]
  attr(nd, "sd_rows") <- rows
  list(data = nd, response = response, id = idv[rows],
       sub_time = obs, sub_status = st)
}
