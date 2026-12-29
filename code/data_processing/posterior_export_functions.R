# posterior summaries from jagsUI output

summarise_param <- function(model_out, param) {
  data.frame(mean   = model_out$mean[[param]],
             median = model_out$q50[[param]],
             sd     = model_out$sd[[param]],
             lci95  = model_out$q2.5[[param]],
             uci95  = model_out$q97.5[[param]],
             parameter = param)
}

summarise_stal_params <- function(model_out, params, depths, stal) {
  do.call(rbind, lapply(params, function(p) {
    cbind(depth_mm = depths, summarise_param(model_out, p))
  })) %>%
    mutate(stal_name = stal)
}

# writes psm_<run_label>_*.csv to out_dir
# time series cropped to age_min-age_max (spin-up/spin-down removed)

export_psm_posteriors <- function(model_out, meta, run_label, out_dir,
                                  age_min = 14000, age_max = 36140) {

  out_file <- function(name) paste0(out_dir, "psm_", run_label, "_", name, ".csv")

  ## time grid ####

  for (p in c("TAP", "T_cave")) {
    cbind(age_yrs = meta$time_grid, summarise_param(model_out, p)) %>%
      filter(age_yrs <= age_max & age_yrs >= age_min) %>%
      write.csv(out_file(paste0(p, "_post")), row.names = FALSE)
  }

  ## age-depth ####

  age_depth <- lapply(c("lsc2", "lsc3"), function(stal) {
    p <- paste0("age_", stal)
    data.frame(age_yrs   = model_out$mean[[p]],
               age_median = model_out$q50[[p]],
               age_sd    = model_out$sd[[p]],
               age_lci95 = model_out$q2.5[[p]],
               age_uci95 = model_out$q97.5[[p]],
               depth_mm  = meta[[paste0("depth_grid_", stal)]],
               stal_name = stal)
  })

  write.csv(do.call(rbind, age_depth), out_file("age_depth_post"), row.names = FALSE)

  ## depth grid params ####
  # nu, f, d44Ca_init on full depth grid; eps_corr, log_nu, d44Ca_stal at d44Ca depths

  stalgrid <- lapply(seq_along(age_depth), function(i) {
    stal <- c("lsc2", "lsc3")[i]
    depth_grid <- meta[[paste0("depth_grid_", stal)]]
    ca_depths <- depth_grid[meta[[paste0("ca_depth_ind_", stal)]]]

    rbind(summarise_stal_params(model_out, paste0(c("nu_", "f_", "d44Ca_init_"), stal),
                                depth_grid, stal),
          summarise_stal_params(model_out, paste0(c("eps_corr_", "log_nu_", "d44Ca_stal_"), stal),
                                ca_depths, stal)) %>%
      left_join(age_depth[[i]], by = c("depth_mm", "stal_name"))
  })

  write.csv(do.call(rbind, stalgrid), out_file("stalgrid_post"), row.names = FALSE)

  ## f(TAP) scalars ####
  # every 100th draw

  f_params <- c("a_f_lsc2", "a_f_lsc3", "b_f_lsc2", "b_f_lsc3", "lambda_weibull", "s_weibull")
  if (!all(f_params %in% names(model_out$sims.list))) return(invisible(NULL))
  thin_ind <- seq(1, length(model_out$sims.list$a_f_lsc2), by = 100)

  f_scalars <- data.frame(draw = thin_ind,
                          lapply(model_out$sims.list[f_params], function(x) x[thin_ind]))

  write.csv(f_scalars, out_file("f_TAP_scalars_post"), row.names = FALSE)
}
