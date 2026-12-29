# helpers for make_ms_figures.R

# f(TAP) ####

# linear * Weibull hybrid, as in lsc_jags_model.R
compute_f <- function(TAP, a_f, b_f, lambda_weibull, s_weibull, TAP_min = 100) {
  h <- pmax(TAP - TAP_min, 0.001)
  G <- 1 - exp(-(h / lambda_weibull)^s_weibull)
  f_raw <- (a_f + b_f * TAP) * G
  return(pmin(pmax(f_raw, 0.001), 0.999))
}

# truncated normal via rejection sampling
rtruncnorm_rej <- function(n, mu, sd, lo = -Inf, hi = Inf) {
  out <- rnorm(n, mu, sd)
  bad <- out < lo | out > hi
  while (any(bad)) {
    out[bad] <- rnorm(sum(bad), mu, sd)
    bad <- out < lo | out > hi
  }
  return(out)
}

# median + mean +- 1 sd per TAP step
summarize_curves <- function(curves, TAP_axis, label) {
  mu <- apply(curves, 2, mean)
  s  <- apply(curves, 2, sd)
  return(data.frame(TAP_mm_yr = TAP_axis,
                    median = apply(curves, 2, median),
                    lci    = mu - s,
                    uci    = mu + s,
                    source = label))
}
