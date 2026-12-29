# removes PCP effects from d18O and d13C using PSM posterior f and T_cave
# (main run, iTraCE + CRACLE T forcing)

# LOAD PACKAGES ####

library(tidyverse)
library(imputeTS)

# READ DATA ####

stal_post <- read.csv("output_primary/psm_itrace_cracle_stalgrid_post.csv")
tcave_post <- read.csv("output_primary/psm_itrace_cracle_T_cave_post.csv")

lsc2_c_o_df <- read.csv("input_data/LSC2_d13C_d18O_data.csv") %>%
  mutate(age_yrs_copra = round(age_yrs, 1)) %>%
  mutate(stal_name = "lsc2") %>%
  select(depth_mm, age_yrs_copra, d18O, d13C, stal_name)

lsc3_c_o_df <- read.csv("input_data/LSC3_d13C_d18O_data.csv") %>%
  mutate(age_yrs_copra = round(age_yrs, 1)) %>%
  mutate(stal_name = "lsc3") %>%
  select(depth_mm, age_yrs_copra, d18O, d13C, stal_name)

# MATCH f AND T_cave TO C/O SAMPLES ####

f_post <- stal_post %>%
  filter(parameter %in% c("f_lsc2", "f_lsc3")) %>%
  select(depth_mm, mean, sd, stal_name, age_yrs) %>%
  rename(mean_f = mean,
         sd_f = sd) %>%
  mutate(age_yrs = round(age_yrs, 0))

T_cave_stal <- data.frame(mean_Tcave = rep(tcave_post$mean, 2),
                          age_yrs = rep(tcave_post$age_yrs, 2),
                          stal_name = rep(c("lsc2", "lsc3"), each = nrow(tcave_post)))

all_co <- rbind(lsc2_c_o_df, lsc3_c_o_df)

co_v_post <- full_join(f_post, T_cave_stal, by = c("age_yrs", "stal_name")) %>%
  arrange(stal_name, desc(age_yrs)) %>%
  mutate(mean_Tcave = na_interpolation(mean_Tcave)) %>%
  full_join(all_co, ., by = c("depth_mm", "stal_name")) %>%
  filter(!is.na(depth_mm)) %>%
  arrange(stal_name, depth_mm) %>%
  group_by(stal_name) %>%
  mutate(mean_Tcave = na_interpolation(mean_Tcave),
         mean_f = na_interpolation(mean_f),
         sd_f = na_interpolation(sd_f),
         age_yrs = na_interpolation(age_yrs)) %>%
  filter(!is.na(d18O))

# PCP CORRECTION ####
# d18O: Rayleigh fractionation with T-dependent HCO3-/CaCO3/CO2 fractionation factors
# d13C: d13C_init = d13C - A * ln(f), A = -5, -8, -11

PCP_corr <- co_v_post %>%
  mutate(alpha18HCO3_H2O = 1/(((2590000*(((mean_Tcave+273.15)**(-2)))+1.89))/1000+1),
         alpha18H2O_CaCO3 = ((2.78*(1000000*((mean_Tcave+273.15)**-2)))-3.39)/1000+1,
         alpha18H2O_CO2aq = (2520000*(((mean_Tcave+273.15))**(-2))+12.12)/1000+1,
         alpha18CO2aq_CO2g = 1/((-1.9585 + ((1.44176*10**3)/(mean_Tcave+273.15))+((-0.160515*10**6)/((mean_Tcave+273.15)**2)))/1000+1),
         alpha18HCO3_CaCO3 = alpha18HCO3_H2O*alpha18H2O_CaCO3,
         alpha18HCO3_CO2 = (((alpha18HCO3_H2O*alpha18H2O_CO2aq*alpha18CO2aq_CO2g))),
         d18Ofrac = (alpha18HCO3_H2O/6)+(alpha18HCO3_CaCO3/2)+(alpha18HCO3_CO2/3)-1,
         PCP_factor = (mean_f^d18Ofrac-1)*1000,
         PCP_factor_sdl = ((mean_f - sd_f)^d18Ofrac-1)*1000,
         PCP_factor_sdu = ((mean_f + sd_f)^d18Ofrac-1)*1000,
         d18O_init = d18O - PCP_factor,
         d18O_init_sdl = d18O - PCP_factor_sdl,
         d18O_init_sdu = d18O - PCP_factor_sdu,
         d13C_init_A5 = d13C - (-5*log(mean_f)),
         d13C_init_A8 = d13C - (-8*log(mean_f)),
         d13C_init_A11 = d13C - (-11*log(mean_f)),
         d13C_init_A5_sdl = d13C - (-5*log(mean_f - sd_f)),
         d13C_init_A5_sdu = d13C - (-5*log(mean_f + sd_f)),
         d13C_init_A8_sdl = d13C - (-8*log(mean_f - sd_f)),
         d13C_init_A8_sdu = d13C - (-8*log(mean_f + sd_f)),
         d13C_init_A11_sdl = d13C - (-11*log(mean_f - sd_f)),
         d13C_init_A11_sdu = d13C - (-11*log(mean_f + sd_f)))

write.csv(PCP_corr, "output_primary/pcp_corrected_C_O_isotopes.csv", row.names = FALSE)
