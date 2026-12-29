model{

  # Ca ISOTOPE PROXY SYSTEM MODEL ####
  # stalagmites LSC2 and LSC3, Lake Shasta Caverns, California
  # d44Ca of calcite as a function of TAP-driven PCP (f), growth rate,
  # cave temperature and d44Ca of the initial solution


  # AGE-DEPTH MODEL ####
  # extension time is a gamma process correlated walk in the depth domain
  # extime in yr/mm

  ## LSC3 age-depth ####

  extime_lsc3[1] ~ dgamma(k_extime, k_extime / mu_extime_lsc3)

  for (j in 2:n_sections_lsc3) {
    # memory parameter phi_extime controls how much adjacent sections correlate
    extime_hat_lsc3[j] <- phi_extime * extime_lsc3[j-1] + (1 - phi_extime) * mu_extime_lsc3
    extime_lsc3[j] ~ dgamma(k_extime, k_extime / extime_hat_lsc3[j])
  }

  # integrate extension times to get ages
  # ages decrease towards the top (younger) of the stalagmite
  age_lsc3[1] <- age_base_lsc3
  for (j in 2:n_depth_lsc3) {
    age_lsc3[j] <- age_lsc3[j-1] - extime_lsc3[j-1] * delta_depth_lsc3[j-1]
  }

  ## LSC2 age-depth ####
  # independent depth grid and extension times, but shared k_extime and phi_extime

  extime_lsc2[1] ~ dgamma(k_extime, k_extime / mu_extime_lsc2)

  for (j in 2:n_sections_lsc2) {
    extime_hat_lsc2[j] <- phi_extime * extime_lsc2[j-1] + (1 - phi_extime) * mu_extime_lsc2
    extime_lsc2[j] ~ dgamma(k_extime, k_extime / extime_hat_lsc2[j])
  }

  age_lsc2[1] <- age_base_lsc2
  for (j in 2:n_depth_lsc2) {
    age_lsc2[j] <- age_lsc2[j-1] - extime_lsc2[j-1] * delta_depth_lsc2[j-1]
  }


  # PRIOR CONVERSIONS ####
  # priors are specified at 100 yr time scales for T/TAP and 1 mm scales for d44Ca_init
  # and then converted to match the actual time step / depth step used in the correlated walk processes

  ## Temperature ####
  phi_T <- pow(phi_T_cent, 0.01)
  tau_T <- (tau_T_cent * (1 - pow(phi_T, 200))) / (1 - pow(phi_T, 2))

  ## Precipitation ####
  phi_TAP <- pow(phi_TAP_cent, 0.01)
  tau_TAP <- (tau_TAP_cent * (1 - pow(phi_TAP, 200))) / (1 - pow(phi_TAP, 2))

  ## d44Ca_init ####
  phi_d44Ca_init <- phi_d44Ca_init_cent
  tau_d44Ca_init <- tau_d44Ca_init_cent


  # ENVIRONMENTAL TIME SERIES ####
  # modelled on a fixed regular time grid (150 yr steps)


  ## Cave temperature ####
  # cave temperature always deviates from a set baseline in an autocorrelated way
  # baseline corresponds approximately to ~6°C LGM land cooling (Seltzer et al., 2021) from present day 16.8°C

  eta_T[1] ~ dnorm(0, tau_T * (1 - pow(phi_T, 2)))

  T_cave[1] <- T_cave_baseline + eta_T[1]

  for (t in 2:n_time) {

    eta_T[t] ~ dnorm(eta_T[t-1] * phi_T^delta_t, tau_T * (1 - phi_T^2)/ (1 - phi_T^(2 * delta_t)))

    T_cave[t] <- T_cave_baseline + eta_T[t]

    }

  ## Precipitation: gamma random walk ####
  # time series collapses back to baseline to avoid unrealistic TAP values
  # eta - correlated walk time step
  # tau - precision
  # phi - autocorrelation term

  eta_TAP[1] <- 1
  TAP[1] <- TAP_baseline

  for (t in 2:n_time) {
    eta_bar_TAP[t] <- (eta_TAP[t-1] - 1) * pow(phi_TAP, delta_t) + 1

    a_TAP[t] <- eta_bar_TAP[t]^2 * tau_TAP * (1 - pow(phi_TAP, 2)) / (1 - pow(phi_TAP, 2 * delta_t))

    l_TAP[t] <- a_TAP[t] / eta_bar_TAP[t]

    eta_TAP[t] ~ dgamma(a_TAP[t], l_TAP[t])

    TAP[t] <- TAP_baseline * eta_TAP[t]
  }


  # KERNEL DEPTH-TIME MAPPING ####
  # maps between depth-domain (stalagmite) and time-domain (environment) grids
  # each depth point gets a Gaussian-weighted average of nearby time-grid values
  # kernel bandwidth ell = 75 yr, window = +/-7 grid points

  ## LSC3 precipitation kernel (all depth points) ####
  for (j in 1:n_depth_lsc3) {
    for (m in 1:n_kern) {
      w_lsc3[j, m] <- exp(-0.5 * pow((age_lsc3[j] - time_grid[time_win_lsc3[j, m]]) / ell, 2))
      w_TAP_lsc3[j, m] <- w_lsc3[j, m] * TAP[time_win_lsc3[j, m]]
    }
    w_sum_lsc3[j] <- max(sum(w_lsc3[j, 1:n_kern]), 1e-10)
    TAP_lsc3[j] <- sum(w_TAP_lsc3[j, 1:n_kern]) / w_sum_lsc3[j]
  }

  ## LSC2 precipitation kernel ####
  for (j in 1:n_depth_lsc2) {
    for (m in 1:n_kern) {
      w_lsc2[j, m] <- exp(-0.5 * pow((age_lsc2[j] - time_grid[time_win_lsc2[j, m]]) / ell, 2))
      w_TAP_lsc2[j, m] <- w_lsc2[j, m] * TAP[time_win_lsc2[j, m]]
    }
    w_sum_lsc2[j] <- max(sum(w_lsc2[j, 1:n_kern]), 1e-10)
    TAP_lsc2[j] <- sum(w_TAP_lsc2[j, 1:n_kern]) / w_sum_lsc2[j]
  }

  ## Temperature kernel at Ca observation depths only ####
  # only needed at depths where we have d44Ca observations (for fractionation calculation)

  for (i in 1:n_ca_lsc3) {
    for (m in 1:n_kern) {
      w_T_lsc3[i, m] <- w_lsc3[ca_depth_ind_lsc3[i], m] * T_cave[time_win_lsc3[ca_depth_ind_lsc3[i], m]]
    }
    T_cave_lsc3[i] <- sum(w_T_lsc3[i, 1:n_kern]) / w_sum_lsc3[ca_depth_ind_lsc3[i]]
  }

  for (i in 1:n_ca_lsc2) {
    for (m in 1:n_kern) {
      w_T_lsc2[i, m] <- w_lsc2[ca_depth_ind_lsc2[i], m] * T_cave[time_win_lsc2[ca_depth_ind_lsc2[i], m]]
    }
    T_cave_lsc2[i] <- sum(w_T_lsc2[i, 1:n_kern]) / w_sum_lsc2[ca_depth_ind_lsc2[i]]
  }


  # LSC3 FORWARD MODEL ####

  ## Growth rate ####
  # convert extension time (yr/mm) to growth rate nu (mm/yr)
  # average adjacent sections for interior points

  nu_lsc3[1] <- 1.0 / extime_lsc3[1]

  for (j in 2:n_sections_lsc3) {
    nu_lsc3[j] <- 1.0 / ((extime_lsc3[j-1] + extime_lsc3[j]) / 2.0)
  }

  nu_lsc3[n_depth_lsc3] <- 1.0 / extime_lsc3[n_sections_lsc3]

  ## PCP fraction f ####
  # f = fraction of Ca remaining in solution after prior calcite precipitation
  # modelled as linear * Weibull hybrid function of precipitation
  #
  # a threshold function h controls activation of Weibull CDF at TAP_min = 100 mm/yr: ensures f -> 0 at very low TAP
  # linear trend (a_f + b_f*TAP) is the main driver at higher TAP
  # per-stalagmite a_f and b_f, shared Weibull parameters lambda_weibull and s_weibull


  for (j in 1:n_depth_lsc3) {
    h_lsc3[j] <- max(TAP_lsc3[j] - TAP_min, 0.001)
    G_lsc3[j] <- 1 - exp(-pow(h_lsc3[j] / lambda_weibull, s_weibull))

    f_raw_lsc3[j] <- (a_f_lsc3 + b_f_lsc3 * TAP_lsc3[j]) * G_lsc3[j]
    f_bar_lsc3[j] <- max(0.001, min(0.999, f_raw_lsc3[j]))

    # convert f to logit space and back to avoid f <= 0 without truncating
    logit_f_bar_lsc3[j] <- log(f_bar_lsc3[j] / (1 - f_bar_lsc3[j]))
    noise_f_lsc3[j] ~ dnorm(0, tau_f) # add noise to f
    f_lsc3[j] <- 1 / (1 + exp(-(logit_f_bar_lsc3[j] + noise_f_lsc3[j])))

    }

  ## d44Ca of initial solution ####
  # the d44Ca composition of the drip water before any PCP occurs
  # varies around mean host rock d44Ca in an autocorrelated way

  eta_d44Ca_init_lsc3[1] <- 0
  d44Ca_init_lsc3[1] ~ dnorm(d44Ca_init_baseline_lsc3, tau_d44Ca_init * (1 - pow(phi_d44Ca_init, 2)))

  for (j in 2:n_depth_lsc3) {
    # adjust walk step precision for variable depth steps
    tau_eta_d44Ca_init_lsc3[j] <- tau_d44Ca_init * (1 - pow(phi_d44Ca_init, 2)) / (1 - pow(phi_d44Ca_init, 2 * delta_depth_lsc3[j-1]))
    eta_d44Ca_init_lsc3[j] ~ dnorm(eta_d44Ca_init_lsc3[j-1] * pow(phi_d44Ca_init, delta_depth_lsc3[j-1]), tau_eta_d44Ca_init_lsc3[j])
    d44Ca_init_lsc3[j] <- d44Ca_init_baseline_lsc3 + eta_d44Ca_init_lsc3[j]
  }

  ## Ca isotope fractionation (at observation depths) ####
  # 1. correct isotopic fractionation for growth rate effects (relative to modern)
  # 2. model drip d44Ca after PCP using f and corrected epsilon (Rayleigh distillation)
  # 3. model stalagmite calcite d44Ca using corrected epsilon

  for (i in 1:n_ca_lsc3) {

    # convert growth rate to log10(nu) in umol/m2/h for fractionation calculation
    nu_umol_lsc3[i] <- nu_lsc3[ca_depth_ind_lsc3[i]] * caco3_density / (1.0E-6 * caco3_molar_mass * 8760)
    log_nu_lsc3[i] <- log(nu_umol_lsc3[i]) / ln10

    # temperature at this Ca observation depth
    T_cave_K_lsc3[i] <- T_cave_lsc3[i] + 273.15
    delta_T_lsc3[i] <- T_cave_lsc3[i] - T_cave_modern # difference from modern cave T

    # growth rate correction to fractionation factor (epsilon)
    # growth rate difference from modern
    delta_log_nu_lsc3[i] <- log_nu_lsc3[i] - log_nu_min_lsc3

    # temperature-dependent growth rate correction factor
    c_nu_lsc3[i] <- a_c * T_cave_K_lsc3[i] + b_c

    # corrected epsilon = modern epsilon + growth rate correction + temperature correction
    eps_corr_lsc3[i] <- eps_modern_lsc3 + c_nu_lsc3[i] * delta_log_nu_lsc3[i] + delta_T_lsc3[i] * m_eps_T
    alpha_lsc3[i] <- eps_corr_lsc3[i]/1000 + 1

    # Rayleigh distillation: drip water d44Ca after PCP
    # reformulated to avoid f^(epsilon) instability when f is very small
    R_drip_lsc3[i] <- (d44Ca_init_lsc3[ca_depth_ind_lsc3[i]]/1000 + 1) * exp((alpha_lsc3[i] - 1) * log(f_lsc3[ca_depth_ind_lsc3[i]]))

    # stalagmite calcite d44Ca = fractionation factor * drip water ratio
    R_stal_lsc3[i] <- alpha_lsc3[i] * R_drip_lsc3[i]
    d44Ca_stal_lsc3[i] <- (R_stal_lsc3[i] - 1) * 1000
  }


  # LSC2 FORWARD MODEL ####
  # same structure as LSC3, separate depth grid and random walks

  ## Growth rate ####

  nu_lsc2[1] <- 1.0 / extime_lsc2[1]

  for (j in 2:n_sections_lsc2) {
    nu_lsc2[j] <- 1.0 / ((extime_lsc2[j-1] + extime_lsc2[j]) / 2.0)
  }

  nu_lsc2[n_depth_lsc2] <- 1.0 / extime_lsc2[n_sections_lsc2]

  ## PCP fraction f ####

  for (j in 1:n_depth_lsc2) {
    h_lsc2[j] <- max(TAP_lsc2[j] - TAP_min, 0.001)
    G_lsc2[j] <- 1 - exp(-pow(h_lsc2[j] / lambda_weibull, s_weibull))

    f_raw_lsc2[j] <- (a_f_lsc2 + b_f_lsc2 * TAP_lsc2[j]) * G_lsc2[j]
    f_bar_lsc2[j] <- max(0.001, min(0.999, f_raw_lsc2[j]))

    logit_f_bar_lsc2[j] <- log(f_bar_lsc2[j] / (1 - f_bar_lsc2[j]))
    noise_f_lsc2[j] ~ dnorm(0, tau_f)
    f_lsc2[j] <- 1 / (1 + exp(-(logit_f_bar_lsc2[j] + noise_f_lsc2[j])))
  }

  ## d44Ca of initial solution ####

  eta_d44Ca_init_lsc2[1] <- 0
  d44Ca_init_lsc2[1] ~ dnorm(d44Ca_init_baseline_lsc2, tau_d44Ca_init * (1 - pow(phi_d44Ca_init, 2)))

  for (j in 2:n_depth_lsc2) {
    tau_eta_d44Ca_init_lsc2[j] <- tau_d44Ca_init * (1 - pow(phi_d44Ca_init, 2)) / (1 - pow(phi_d44Ca_init, 2 * delta_depth_lsc2[j-1]))
    eta_d44Ca_init_lsc2[j] ~ dnorm(eta_d44Ca_init_lsc2[j-1] * pow(phi_d44Ca_init, delta_depth_lsc2[j-1]), tau_eta_d44Ca_init_lsc2[j])
    d44Ca_init_lsc2[j] <- d44Ca_init_baseline_lsc2 + eta_d44Ca_init_lsc2[j]
  }

  ## Ca isotope fractionation ####

  for (i in 1:n_ca_lsc2) {
    nu_umol_lsc2[i] <- nu_lsc2[ca_depth_ind_lsc2[i]] * caco3_density / (1.0E-6 * caco3_molar_mass * 8760)
    log_nu_lsc2[i] <- log(nu_umol_lsc2[i]) / ln10

    T_cave_K_lsc2[i] <- T_cave_lsc2[i] + 273.15
    delta_T_lsc2[i] <- T_cave_lsc2[i] - T_cave_modern

    delta_log_nu_lsc2[i] <- log_nu_lsc2[i] - log_nu_min_lsc2
    c_nu_lsc2[i] <- a_c * T_cave_K_lsc2[i] + b_c
    eps_corr_lsc2[i] <- eps_modern_lsc2 + c_nu_lsc2[i] * delta_log_nu_lsc2[i] + delta_T_lsc2[i] * m_eps_T
    alpha_lsc2[i] <- eps_corr_lsc2[i]/1000 + 1

    R_drip_lsc2[i] <- (d44Ca_init_lsc2[ca_depth_ind_lsc2[i]]/1000 + 1) * exp((alpha_lsc2[i] - 1) * log(f_lsc2[ca_depth_ind_lsc2[i]]))
    R_stal_lsc2[i] <- alpha_lsc2[i] * R_drip_lsc2[i]
    d44Ca_stal_lsc2[i] <- (R_stal_lsc2[i] - 1) * 1000
  }


  # LIKELIHOODS ####

  ## U-Th dates ####
  # student-t distribution allows down-weighting of dates in stratigraphic violation

  for (i in 1:n_uth_lsc3) {
    lsc3_u_th_age_meas[i] ~ dt(age_lsc3[uth_depth_ind_lsc3[i]],
                                pow(lsc3_u_th_age_error[i] / 2, -2),
                                df_uth)
  }

  for (i in 1:n_uth_lsc2) {
    lsc2_u_th_age_meas[i] ~ dt(age_lsc2[uth_depth_ind_lsc2[i]],
                                pow(lsc2_u_th_age_error[i] / 2, -2),
                                df_uth)
  }

  ## MAT forcing ####
  # evaluate cave temperature against MAT forcing data

  for (i in 1:n_MAT) {
    MAT_meas[i] ~ dnorm(T_cave[MAT_time_ind[i]], tau_MAT)
  }

  ## d44Ca observations ####

  for (i in 1:n_ca_lsc3) {
    d44Ca_meas_lsc3[i] ~ dnorm(d44Ca_stal_lsc3[i], tau_d44Ca)
  }

  for (i in 1:n_ca_lsc2) {
    d44Ca_meas_lsc2[i] ~ dnorm(d44Ca_stal_lsc2[i], tau_d44Ca)
  }


  # PRIORS ####

  ## Constants ####
  caco3_molar_mass <- 100.0869 # g/mol or ug/umol
  caco3_density <- 2.71 # g/cm^3
  ln10 <- 2.302585093
  T_cave_modern <- 16.8
  tau_MAT <- pow(2, -2)
  tau_d44Ca <- pow(0.04, -2)

  ## gamma-process growth model ####
  # mu_extime = prior mean extension time (yr/mm) for each stalagmite
  # k_extime = shape parameter (higher = less variation between sections)
  # phi_extime = memory: how much adjacent sections correlate (1 = highly correlated)

  mu_extime_lsc3 ~ dnorm(130, pow(50, -2)) T(10, 1000)
  mu_extime_lsc2 ~ dnorm(80, pow(30, -2)) T(10, 500)
  k_extime ~ dgamma(50, 10) # mean = 5
  phi_extime ~ dbeta(8, 2) # mean = 0.8, favours high memory
  age_base_lsc3 ~ dnorm(35834, pow(500, -2)) # age at base of LSC3
  age_base_lsc2 ~ dnorm(31527, pow(500, -2))

  ## Precipitation ####
  # priors centred at 100 yr time scale

  phi_TAP_cent ~ dbeta(20, 5) # temporal autocorrelation
  tau_TAP_cent ~ dgamma(25, 0.25) # precision of innovations
  TAP_baseline ~ dnorm(1200, pow(1, -2)) # baseline TAP (mm/yr)

  ## PCP fraction f — linear*Weibull hybrid ####

  # Weibull parameters (shared between stalagmites)
  # lambda_weibull = scale parameter; controls range of distribution and steepness of early f increase
  # s_weibull = shape parameter; controls skewness and speed of increase onset
  lambda_weibull ~ dnorm(250, pow(50, -2)) T(50, )
  s_weibull ~ dnorm(2.0, pow(0.5, -2)) T(0.5, )
  TAP_min <- 100 # offset: Weibull CDF starts activating above this TAP (mm/yr)

  # per-stalagmite linear coefficients
  a_f_lsc3 ~ dnorm(0.70, pow(0.08, -2)) T(0.3, 1.0) # intercept
  a_f_lsc2 ~ dnorm(0.70, pow(0.08, -2)) T(0.3, 1.0)
  b_f_lsc3 ~ dnorm(0.00012, pow(0.00005, -2)) T(0, 0.001) # slope
  b_f_lsc2 ~ dnorm(0.00012, pow(0.00005, -2)) T(0, 0.001)

  # logit noise
  tau_f <- pow(0.05, -2)

  ## Temperature ####
  # centred at 100 yr time scale

  tau_T_cent ~ dgamma(35, 5)
  phi_T_cent ~ dbeta(10, 5)
  T_cave_baseline ~ dnorm(10.6, pow(0.1, -2)) # baseline cave air temperature (°C)

  ## Growth rate correction ####
  # correct isotopic fractionation between water and calcite for growth rate effects
  # eps_modern is the fractionation under modern (minimum) growth conditions

  log_nu_min_lsc3 ~ dnorm(-2, pow(0.1, -2)) # modern log10(nu) for LSC3
  log_nu_min_lsc2 ~ dnorm(-2.6, pow(0.1, -2)) # modern log10(nu) for LSC2

  eps_modern_lsc3 ~ dnorm(-0.402, pow(0.015, -2))
  eps_modern_lsc2 ~ dnorm(-0.402, pow(0.015, -2))

  # linear relationship between temperature and growth rate correction factor
  a_c ~ dnorm(0.00032, pow(0.00001, -2))
  b_c ~ dnorm(-0.15, pow(0.01, -2))

  # temperature dependence of epsilon
  # Reynard et al., 2011, Geochim Cosmochim Acta
  m_eps_T ~ dnorm(0.007, pow(0.0001, -2))

  ## Ca isotopes of initial solution ####

  d44Ca_init_baseline_lsc3 ~ dnorm(-0.385, pow(0.015, -2))
  d44Ca_init_baseline_lsc2 ~ dnorm(-0.385, pow(0.015, -2))
  phi_d44Ca_init_cent ~ dbeta(20, 5)
  tau_d44Ca_init_cent ~ dgamma(30000, 10)

  ## U-Th Student-t degrees of freedom ####

  df_uth ~ dgamma(5, 1)

}
