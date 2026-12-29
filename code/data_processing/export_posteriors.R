# posterior summaries of the three PSM runs (run_psm.R) -> output_primary/

library(tidyverse)

source("code/data_processing/posterior_export_functions.R")

run_dir <- "output_primary/psm_runs/"

for (t_forcing in c("itrace_cracle", "cracle", "fixed")) {
  model_out <- readRDS(paste0(run_dir, "psm_", t_forcing, "_jags_out.rds"))
  meta <- readRDS(paste0(run_dir, "psm_", t_forcing, "_metadata.rds"))

  export_psm_posteriors(model_out, meta, t_forcing, "output_primary/")

  rm(model_out)
  gc()
}
