
# build depth grids
# creates a variable-resolution depth grid that:
#  - includes all observation depths (U-Th and d44Ca) as exact grid points
#  - fills gaps between observations with points spaced at ~target_yr in age
#  - adapts spacing to local accumulation rate via the age function

build_var_grid_with_obs <- function(depth_max, depth_min, age_fn,
                                    obs_depths, target_yr = 150,
                                    min_step = 0.2, max_step = 5.0) {

  # expand grid boundaries to include all observation depths
  depth_max <- max(depth_max, max(obs_depths))
  depth_min <- min(depth_min, min(obs_depths))

  # collect required depths (boundaries + all observations)
  required <- sort(unique(c(depth_max, depth_min, round(obs_depths, 4))), decreasing = TRUE)

  # for each gap between required depths, fill with points equally spaced in age

  fill_gap <- function(i) {
    from <- required[i]
    to   <- required[i + 1]
    gap  <- from - to

    # probe the age function densely across the gap
    probe_depths <- seq(from, to, length.out = max(3, ceiling(gap / 0.1)))
    probe_ages   <- age_fn(probe_depths)

    # how many fill points fit at target_yr spacing?
    age_span <- abs(probe_ages[length(probe_ages)] - probe_ages[1])
    n_fill   <- max(0, floor(age_span / target_yr) - 1)

    if (n_fill < 1) return(numeric(0))

    # place fill points at equal age intervals, interpolate back to depth
    target_ages  <- seq(probe_ages[1], probe_ages[length(probe_ages)], length.out = n_fill + 2)
    target_ages  <- target_ages[-c(1, length(target_ages))] # drop endpoints (= required depths)
    age_to_depth <- approxfun(probe_ages, probe_depths, rule = 2)
    fill_depths  <- round(age_to_depth(target_ages), 1)

    # removre points too close to the gap endpoints
    fill_depths[fill_depths < (from - min_step * 0.5) &
                fill_depths > (to   + min_step * 0.5)]
  }

  fill_points <- unlist(lapply(seq_len(length(required) - 1), fill_gap))
  all_depths  <- sort(unique(c(required, fill_points)), decreasing = TRUE)
  return(all_depths)
}

# verify if observation depths sit on depth grid points

verify_obs_in_grid <- function(obs_depths, grid, label) {
  obs_in_range <- obs_depths[obs_depths >= min(grid) & obs_depths <= max(grid)]
  offsets <- sapply(obs_in_range, function(d) min(abs(grid - d)))
  n_exact <- sum(offsets < 1e-3)
  cat(sprintf("  %s: %d/%d obs at exact grid pts (max offset = %.4f mm)\n",
              label, n_exact, length(obs_in_range), max(offsets)))
}

# build kernel window
build_window <- function(init_map, n_depth, n_time, n_kern, kern_half) {
  win <- matrix(0L, nrow = n_depth, ncol = n_kern)
  for (k in 1:n_depth) {
    center <- init_map[k]
    for (w in 1:n_kern) {
      idx <- center - kern_half + w - 1
      win[k, w] <- max(1L, min(n_time, idx))
    }
  }
  return(win)
}

# initial values
# fixed_T = TRUE omits the cave temperature parameters (lsc_jags_model_fixedT.R)

make_inits <- function(chain_id, extime_init_lsc3, extime_init_lsc2, fixed_T = FALSE) {
  set.seed(42 + chain_id)

  inits_age_TAP <- list(
    # age-depth
    mu_extime_lsc3 = mean(extime_init_lsc3) + rnorm(1, 0, 5),
    mu_extime_lsc2 = mean(extime_init_lsc2) + rnorm(1, 0, 3),
    k_extime       = rgamma(1, 50, 10),
    phi_extime     = rbeta(1, 8, 2),
    age_base_lsc3  = rnorm(1, 35834, 50),
    age_base_lsc2  = rnorm(1, 31527, 50),
    extime_lsc3    = pmax(extime_init_lsc3 * exp(rnorm(length(extime_init_lsc3), 0, 0.05)), 10),
    extime_lsc2    = pmax(extime_init_lsc2 * exp(rnorm(length(extime_init_lsc2), 0, 0.05)), 10),

    # TAP
    phi_TAP_cent = rbeta(1, 20, 5),
    tau_TAP_cent = rgamma(1, 25, 0.25),
    TAP_baseline = rnorm(1, 1200, 0.5)
  )

  # temperature
  inits_T <- if (fixed_T) list() else list(
    tau_T_cent      = rgamma(1, 35, 5),
    phi_T_cent      = rbeta(1, 10, 5),
    T_cave_baseline = rnorm(1, 10.6, 0.05)
  )

  inits_ca <- list(
    # fractionation
    eps_modern_lsc3 = rnorm(1, -0.402, 0.005),
    eps_modern_lsc2 = rnorm(1, -0.402, 0.005),
    a_c             = rnorm(1, 0.00032, 0.000002),
    b_c             = rnorm(1, -0.15, 0.002),
    m_eps_T         = rnorm(1, 0.007, 0.00002),
    log_nu_min_lsc3 = rnorm(1, -2, 0.02),
    log_nu_min_lsc2 = rnorm(1, -2.6, 0.02),

    # d44Ca_init
    d44Ca_init_baseline_lsc3 = rnorm(1, -0.385, 0.005),
    d44Ca_init_baseline_lsc2 = rnorm(1, -0.385, 0.005),
    phi_d44Ca_init_cent      = rbeta(1, 20, 5),
    tau_d44Ca_init_cent      = rgamma(1, 30000, 10),

    # U-Th
    df_uth = rgamma(1, 5, 1),

    # f(TAP): per-stalagmite linear coefficients
    a_f_lsc3 = rnorm(1, 0.70, 0.02),
    a_f_lsc2 = rnorm(1, 0.70, 0.02),
    b_f_lsc3 = rnorm(1, 0.00012, 0.00001),
    b_f_lsc2 = rnorm(1, 0.00012, 0.00001),

    # f(TAP): shared Weibull gate
    lambda_weibull = rnorm(1, 250, 20),
    s_weibull      = rnorm(1, 2.0, 0.2)
  )

  return(c(inits_age_TAP, inits_T, inits_ca))
}
