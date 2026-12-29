# runs the Ca isotope PSM (lsc_jags_model.R) for LSC2 and LSC3
#
# stalagmite age-depth models on independent variable-resolution depth grids
# (~150 yr steps); environmental time series (T_cave, TAP) on a regular
# 150 yr time grid; Gaussian kernels map between depth and time domains
#
# t_forcing selects the cave temperature forcing:
#   "itrace_cracle" - iTraCE + CRACLE spliced MAT (main run)
#   "cracle"        - CRACLE MAT only
#   "fixed"         - cave T fixed at T_fixed (lsc_jags_model_fixedT.R)

t_forcing <- "itrace_cracle"

# LOAD PACKAGES ####

library(jagsUI)
library(tidyverse)

source("code/psm/lsc_model_functions.R")

# RUN SETTINGS ####

burnin   <- 30000
post     <- 50000
n_chains <- 10
thin     <- 5
n_iter   <- burnin + post

cracle_offset <- 8.1 # CRACLE anomaly -> absolute MAT (°C)
T_fixed <- 6.35      # modern MAT - 6°C (~Pleistocene mean MAT anomaly)

out_dir <- "output_primary/psm_runs/"

# READ DATA ####

## U/Th ages ####

lsc_ages <- read.csv("input_data/LSC_U_Th_dates.csv")

lsc3_ages <- lsc_ages %>%
  filter(stal_name == "LSC3") %>%
  select(sample_id, stal_name, depth_mm, age_corr_yr_BP, age_corr_yr_BP_error) %>%
  arrange(desc(depth_mm))

lsc2_ages <- lsc_ages %>%
  filter(stal_name == "LSC2") %>%
  select(sample_id, stal_name, depth_mm, age_corr_yr_BP, age_corr_yr_BP_error) %>%
  arrange(desc(depth_mm))

## d44Ca data ####

lsc3_ca_df <- read.csv("input_data/LSC3_d44Ca_data.csv") %>%
  filter(!is.na(d44Ca_BSE)) %>%
  arrange(desc(depth_mm))

lsc2_ca_df <- read.csv("input_data/LSC2_d44Ca_data.csv") %>%
  filter(!is.na(d44Ca_BSE)) %>%
  arrange(desc(depth_mm))

## T data ####

if (t_forcing == "itrace_cracle") {
  mat_df <- read.csv("input_data/Shasta_iTraCE_plus_CRACLE_spliced.csv") %>%
    mutate(age_calBP = age_ka_BP * 1000) %>%
    arrange(desc(age_calBP))
}

if (t_forcing == "cracle") {
  mat_df <- read.csv("input_data/CRACLE_MAT_condi_origk.csv") %>%
    rename(age_ka_BP = ka, cracle_anomaly = avg.dif) %>%
    mutate(itrace_scale_MAT = cracle_anomaly + cracle_offset,
           age_calBP = age_ka_BP * 1000) %>%
    arrange(desc(age_calBP))
}

# DEPTH GRIDS ####
# variable depth resolution targeting ~150 yr steps, using U/Th ages as guide

## LSC3 ####

lsc3_age_fn <- approxfun(x = rev(lsc3_ages$depth_mm),
                         y = rev(lsc3_ages$age_corr_yr_BP), rule = 2)

depth_grid_lsc3 <- build_var_grid_with_obs(
  ceiling(max(lsc3_ages$depth_mm)),
  floor(min(lsc3_ages$depth_mm)),
  lsc3_age_fn,
  obs_depths = c(lsc3_ca_df$depth_mm, lsc3_ages$depth_mm),
  target_yr = 150
)

n_depth_lsc3 <- length(depth_grid_lsc3)
n_sections_lsc3 <- n_depth_lsc3 - 1
delta_depth_lsc3 <- abs(diff(depth_grid_lsc3))
age_init_lsc3 <- lsc3_age_fn(depth_grid_lsc3)

## LSC2 ####

lsc2_age_fn <- approxfun(x = rev(lsc2_ages$depth_mm),
                         y = rev(lsc2_ages$age_corr_yr_BP), rule = 2)

depth_grid_lsc2 <- build_var_grid_with_obs(
  ceiling(max(lsc2_ages$depth_mm)),
  floor(min(lsc2_ages$depth_mm)),
  lsc2_age_fn,
  obs_depths = c(lsc2_ca_df$depth_mm, lsc2_ages$depth_mm),
  target_yr = 150
)

n_depth_lsc2 <- length(depth_grid_lsc2)
n_sections_lsc2 <- n_depth_lsc2 - 1
delta_depth_lsc2 <- abs(diff(depth_grid_lsc2))
age_init_lsc2 <- lsc2_age_fn(depth_grid_lsc2)

verify_obs_in_grid(lsc3_ca_df$depth_mm, depth_grid_lsc3, "LSC3 d44Ca")
verify_obs_in_grid(lsc2_ca_df$depth_mm, depth_grid_lsc2, "LSC2 d44Ca")
verify_obs_in_grid(lsc3_ages$depth_mm, depth_grid_lsc3, "LSC3 U-Th")
verify_obs_in_grid(lsc2_ages$depth_mm, depth_grid_lsc2, "LSC2 U-Th")

# TIME GRID ####
# 150 yr steps, incl. spin-up and spin-down beyond the stalagmite age range

delta_t <- 150
time_grid <- seq(37000, 10000, by = -delta_t)
n_time <- length(time_grid)

## kernel windows ####

ell <- 75 # bandwidth (yr)
kern_half <- 7 # half-window (grid points)
n_kern <- 2 * kern_half + 1

lsc3_init_map <- sapply(age_init_lsc3, function(a) which.min(abs(time_grid - a)))
lsc2_init_map <- sapply(age_init_lsc2, function(a) which.min(abs(time_grid - a)))

time_win_lsc3 <- build_window(lsc3_init_map, n_depth_lsc3, n_time, n_kern, kern_half)
time_win_lsc2 <- build_window(lsc2_init_map, n_depth_lsc2, n_time, n_kern, kern_half)

# OBSERVATION INDICES ####

## U/Th ####

lsc3_uth_in_range <- lsc3_ages %>%
  filter(depth_mm >= min(depth_grid_lsc3) & depth_mm <= max(depth_grid_lsc3))

uth_depth_ind_lsc3 <- sapply(lsc3_uth_in_range$depth_mm, function(d) {
  which.min(abs(depth_grid_lsc3 - d))
})

lsc2_uth_in_range <- lsc2_ages %>%
  filter(depth_mm >= min(depth_grid_lsc2) & depth_mm <= max(depth_grid_lsc2))

uth_depth_ind_lsc2 <- sapply(lsc2_uth_in_range$depth_mm, function(d) {
  which.min(abs(depth_grid_lsc2 - d))
})

## d44Ca ####

lsc3_ca_in_range <- lsc3_ca_df %>%
  filter(depth_mm >= min(depth_grid_lsc3) & depth_mm <= max(depth_grid_lsc3))

ca_depth_ind_lsc3 <- sapply(lsc3_ca_in_range$depth_mm, function(d) {
  which.min(abs(depth_grid_lsc3 - d))
})

lsc2_ca_in_range <- lsc2_ca_df %>%
  filter(depth_mm >= min(depth_grid_lsc2) & depth_mm <= max(depth_grid_lsc2))

ca_depth_ind_lsc2 <- sapply(lsc2_ca_in_range$depth_mm, function(d) {
  which.min(abs(depth_grid_lsc2 - d))
})

# BIN-AVERAGE T FORCING ####
# decadal iTraCE and centennial CRACLE binned to the 150 yr time grid

if (t_forcing != "fixed") {
  mat_in_range <- mat_df %>%
    filter(age_calBP >= min(time_grid) - 500 &
             age_calBP <= max(time_grid) + 500)

  mat_in_range$time_ind <- sapply(mat_in_range$age_calBP, function(a) {
    which.min(abs(time_grid - a))
  })

  mat_binned <- aggregate(itrace_scale_MAT ~ time_ind, data = mat_in_range, FUN = mean)
  mat_binned <- mat_binned[order(mat_binned$time_ind), ]
}

# JAGS INPUT ####

jags_data <- list(
  # depth grids
  delta_depth_lsc3 = delta_depth_lsc3,
  n_depth_lsc3     = n_depth_lsc3,
  n_sections_lsc3  = n_sections_lsc3,
  delta_depth_lsc2 = delta_depth_lsc2,
  n_depth_lsc2     = n_depth_lsc2,
  n_sections_lsc2  = n_sections_lsc2,

  # time grid
  n_time    = n_time,
  delta_t   = delta_t,
  time_grid = time_grid,

  # kernels
  n_kern        = n_kern,
  ell           = ell,
  time_win_lsc3 = time_win_lsc3,
  time_win_lsc2 = time_win_lsc2,

  # U/Th ages
  n_uth_lsc3          = nrow(lsc3_uth_in_range),
  n_uth_lsc2          = nrow(lsc2_uth_in_range),
  lsc3_u_th_age_meas  = lsc3_uth_in_range$age_corr_yr_BP,
  lsc3_u_th_age_error = lsc3_uth_in_range$age_corr_yr_BP_error,
  uth_depth_ind_lsc3  = uth_depth_ind_lsc3,
  lsc2_u_th_age_meas  = lsc2_uth_in_range$age_corr_yr_BP,
  lsc2_u_th_age_error = lsc2_uth_in_range$age_corr_yr_BP_error,
  uth_depth_ind_lsc2  = uth_depth_ind_lsc2,

  # d44Ca
  n_ca_lsc3         = nrow(lsc3_ca_in_range),
  n_ca_lsc2         = nrow(lsc2_ca_in_range),
  d44Ca_meas_lsc3   = lsc3_ca_in_range$d44Ca_BSE,
  d44Ca_meas_lsc2   = lsc2_ca_in_range$d44Ca_BSE,
  ca_depth_ind_lsc3 = ca_depth_ind_lsc3,
  ca_depth_ind_lsc2 = ca_depth_ind_lsc2
)

if (t_forcing == "fixed") {
  jags_data$T_fixed <- T_fixed
} else {
  jags_data$n_MAT        <- nrow(mat_binned)
  jags_data$MAT_meas     <- mat_binned$itrace_scale_MAT
  jags_data$MAT_time_ind <- mat_binned$time_ind
}

metadata <- list(
  t_forcing = t_forcing,
  depth_grid_lsc3 = depth_grid_lsc3, depth_grid_lsc2 = depth_grid_lsc2,
  delta_depth_lsc3 = delta_depth_lsc3, delta_depth_lsc2 = delta_depth_lsc2,
  age_init_lsc3 = age_init_lsc3, age_init_lsc2 = age_init_lsc2,
  time_grid = time_grid, delta_t = delta_t, n_time = n_time,
  lsc3_uth_in_range = lsc3_uth_in_range, lsc2_uth_in_range = lsc2_uth_in_range,
  lsc3_ca_in_range = lsc3_ca_in_range, lsc2_ca_in_range = lsc2_ca_in_range,
  ca_depth_ind_lsc3 = ca_depth_ind_lsc3, ca_depth_ind_lsc2 = ca_depth_ind_lsc2,
  ell = ell, n_kern = n_kern,
  time_win_lsc3 = time_win_lsc3, time_win_lsc2 = time_win_lsc2
)

saveRDS(metadata, paste0(out_dir, "psm_", t_forcing, "_metadata.rds"))

# INITIAL VALUES ####

extime_init_lsc3 <- abs(diff(age_init_lsc3)) / delta_depth_lsc3
extime_init_lsc2 <- abs(diff(age_init_lsc2)) / delta_depth_lsc2

inits_list <- lapply(1:n_chains, make_inits,
                     extime_init_lsc3 = extime_init_lsc3,
                     extime_init_lsc2 = extime_init_lsc2,
                     fixed_T = (t_forcing == "fixed"))

# PARAMETERS TO SAVE ####

params_T <- c(
  "T_cave_baseline",
  "phi_T_cent",
  "tau_T_cent",
  "phi_T",
  "tau_T"
)

params <- c(
  "age_lsc3", "age_lsc2",                       # age-depth model
  "extime_lsc3", "extime_lsc2",                 # extension time (yr/mm)
  "mu_extime_lsc3", "mu_extime_lsc2",
  "k_extime", "phi_extime",
  "age_base_lsc3", "age_base_lsc2",
  "nu_lsc3", "nu_lsc2",                         # growth rate (mm/yr)
  "log_nu_lsc3", "log_nu_lsc2",                 # log10 growth rate (umol/m2/h)
  "TAP", "T_cave",                              # environmental time series
  "phi_TAP_cent", "tau_TAP_cent", "TAP_baseline",
  "phi_TAP", "tau_TAP",
  if (t_forcing != "fixed") params_T,
  "f_lsc3", "f_lsc2",                           # fraction of Ca remaining
  "eps_corr_lsc3", "eps_corr_lsc2",             # corrected fractionation
  "eps_modern_lsc3", "eps_modern_lsc2",
  "a_c", "b_c",
  "c_nu_lsc2", "c_nu_lsc3",
  "m_eps_T",
  "log_nu_min_lsc3", "log_nu_min_lsc2",
  "d44Ca_stal_lsc3", "d44Ca_stal_lsc2",         # modelled d44Ca
  "d44Ca_init_lsc3", "d44Ca_init_lsc2",         # initial solution d44Ca
  "d44Ca_init_baseline_lsc3", "d44Ca_init_baseline_lsc2",
  "phi_d44Ca_init_cent", "tau_d44Ca_init_cent",
  "a_f_lsc3", "a_f_lsc2",                       # f(TAP) linear coefficients
  "b_f_lsc3", "b_f_lsc2",
  "lambda_weibull", "s_weibull",                # f(TAP) Weibull gate
  "df_uth"                                      # U/Th Student-t df
)

# RUN MODEL ####

model_file <- ifelse(t_forcing == "fixed",
                     "code/psm/lsc_jags_model_fixedT.R",
                     "code/psm/lsc_jags_model.R")

jags_out <- jagsUI::jags(data = jags_data,
                         inits = inits_list,
                         parameters.to.save = params,
                         model.file = model_file,
                         n.chains = n_chains,
                         n.adapt = 500,
                         n.iter = n_iter,
                         n.burnin = burnin,
                         n.thin = thin,
                         parallel = TRUE)

saveRDS(jags_out, paste0(out_dir, "psm_", t_forcing, "_jags_out.rds"), compress = FALSE)
