# manuscript figures (main text + SI)


# LOAD PACKAGES ####

library(tidyverse)
library(patchwork)
library(ggnewscale)
library(scales)
library(imputeTS)
# maps (Fig 6)
library(terra)
library(rnaturalearth)
library(sf)

source("plotting/ms_figure_functions.R")


# CONSTANTS ####

out_path <- "plotting/figures/"

## figure themes, sizes ####

plot_stack_theme <- theme_minimal(base_size = 9)+
  theme(panel.grid.minor = element_blank())

theme_set(plot_stack_theme)

theme_map <- theme_minimal(base_size = 7) %+replace%
  theme(panel.grid       = element_blank(),
        panel.background = element_rect(fill = "#f7f7f7", colour = NA),
        axis.text        = element_text(size = 8),
        axis.title       = element_blank(),
        plot.margin      = margin(2, 1, 2, 1),
        legend.position  = "bottom",
        legend.box       = "horizontal",
        legend.box.just  = "bottom") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(face = "bold", hjust = 0.5),
        plot.tag = element_text(face = "bold"),
        plot.tag.position = c(0.05, 0.98))

# dimensions in mm

fig_width_ohc <- 140 # 1.5 columns
fig_width_dc <- 190 # double column

fig_height_fullpage <- 240
fig_height_halfpage <- 120
fig_height_thirdpage <- 80

fig_dpi <- 300

## labels ####

ca_ylab <- expression(italic(delta)^44*'Ca (‰ BSE)' )

e_corr_lab <- expression(epsilon['corr'])
d44ca_init_lab <- expression('Initial '*~~italic(delta)^44*'Ca' )
d44ca_init_tag <- expression(italic(delta)^44*'Ca'['init'] )

clab <- expression(italic(delta)^13*'C (‰ VPDB)' )
olab_vpdb <- expression(italic(delta)^18*'O (‰ VPDB)' )
olab_vsmow <- expression(italic(delta)^18*'O (‰ VSMOW)' )

f_lab <- expression(italic('f')*' - frac. of init. [Ca]')

mat_lab <- expression("MAT ("*degree*"C)")
tcave_lab <- expression("Estimated cave T ("*degree*"C)")

## axis limits, breaks ####

xlim_t_full <- c(13800, 36200)
xbreaks_t_full <- 13

xlim_lgm_anom <- c(10500, 24000)
xbreaks_lgm <- 7

s8_xlim <- c(13900, 36100)
s8_zoom_x <- c(13900, 22000)

t_ymin <- 2.4
t_ymax <- 11

tag_hjust <- 0
tag_x <- 14000

## colors & alpha ####

# LSC2 darker shade, LSC3 lighter shade

prpal       <- "#2E5E94"               # TAP
fpal        <- c("#1F7A74", "#6CBFB9") # f
Dcorr_pal   <- c("#A07814", "#ECCF6B") # eps_corr
ca_init_pal <- c("#8D5E57", "#D3B2A6") # d44Ca_init
R_pal       <- c("#CA5E1C", "#F4B07A") # growth rate
ca_colpal   <- c("#4E443D", "#ABA197") # d44Ca measured

# named: fill scale is trained in layer order
ca_fillpal  <- c(
  "lsc2:d44Ca_meas" = "#4E443D",
  "lsc3:d44Ca_meas" = "#ABA197",
  "lsc2:d44Ca_stal" = "#9C6E82",
  "lsc3:d44Ca_stal" = "#D9C2CB"
)

proxypal <- character(12)
proxypal[1]  <- "#3A1994"   # LSC2 d18O
proxypal[4]  <- "#8B75CD"   # LSC3 d18O
proxypal[8]  <- "#EC7272"   # LSC3 d13C
proxypal[12] <- "#B22020"   # LSC2 d13C

event_colors <- c("#EEB248", # GI
                  "#74A7D6") # HS

alpha_events <- 0.28

# T forcing
tpal <- c("iTraCE" = "#A98065", "CRACLE" = "#6B4226")

# iTraCE all forcings
col_itrace <- "#2D2D2D"

# Oster et al. 2023 iCESM runs
oster_pal <- c("16ka-FWF" = "#6C1D0E", "16ka" = "#C27668")

surprise_color <- "#7DADA7"

# COPRA vs PSM age models
agemodel_color <- c("COPRA" = "#6B5B95", "PSM" = "#9C6E82")
agemodel_fill  <- c("COPRA" = "#BFB5D6", "PSM" = "#D9C2CB")

# Fig 6 AR anomaly
anom_colors_14 <- c(colorRampPalette(c("#67001f", "#fddbc7"))(7),
                    colorRampPalette(c("#d1e5f0", "#053061"))(7))

# S8: alternative T-forcing run
s8_alt_col <- "#DB373A"

## line widths, sizes ####

f2_border_size_r <- 0.4
f2_border_size_l <- f2_border_size_r

f2_point_size <- 2

HS1_lwd <- 0.8

## reference values ####

modern_ref_values <- data.frame(parameter = c("d44Ca_init",
                                              "eps_corr"),
                                ref_min = c(-0.46, -0.6),
                                ref_max = c(-0.31, -0.27),
                                ref_mean = c(-0.385, -0.395))

# CRACLE anomaly -> MAT; splice age of the iTraCE + CRACLE T forcing
cracle_offset <- 8.1
cracle_splice_age <- 20000

# model 150-yr time grid
time_grid <- seq(37000, 10000, by = -150)

# Rayleigh f (S6)
mean_hostrock <- -0.385
min_hostrock <- -0.46
mean_alpha <- 0.9996

# S8 fixed-T run
t_fixed_pleistmean <- 6.35


# LOAD DATA ####

## event chronologies ####

# Rasmussen et al., 2014, https://www.sciencedirect.com/science/article/pii/S0277379114003485#tbl2
DO_strat <- read.csv("input_data/Rasmussen2014_DO_event_chronology.csv")

# mojave ground water discharge times
mojave <- read.csv("input_data/Springer2015_TableS2_Mojave_GW.csv")

ngrip <- read.csv("input_data/GICC05_NGRIP_20y_10sep2007.csv")

## stalagmite data ####

lsc2_ca_df <- read.csv("input_data/LSC2_d44Ca_data.csv")
lsc2_c_o_df <- read.csv("input_data/LSC2_d13C_d18O_data.csv")
lsc3_ca_df <- read.csv("input_data/LSC3_d44Ca_data.csv")
lsc3_c_o_df <- read.csv("input_data/LSC3_d13C_d18O_data.csv")

lsc_ages <- read.csv("input_data/LSC_U_Th_dates.csv")

lsc2_copra <- read.csv("input_data/LSC2_copra_ageModel.csv")
lsc3_copra <- read.csv("input_data/LSC3_copra_ageModel.csv")

## model output ####

prcp_post <- read.csv("output_primary/psm_itrace_cracle_TAP_post.csv")
Tcave_post <- read.csv("output_primary/psm_itrace_cracle_T_cave_post.csv")
stal_post <- read.csv("output_primary/psm_itrace_cracle_stalgrid_post.csv")
agedepth <- read.csv("output_primary/psm_itrace_cracle_age_depth_post.csv")
f_TAP_scalars_post <- read.csv("output_primary/psm_itrace_cracle_f_TAP_scalars_post.csv")

PCP_corr <- read.csv("output_primary/pcp_corrected_C_O_isotopes.csv")

# T-forcing sensitivity runs (S8)
stal_post_cracle <- read.csv("output_primary/psm_cracle_stalgrid_post.csv")
Tcave_post_cracle <- read.csv("output_primary/psm_cracle_T_cave_post.csv")
stal_post_fixedT <- read.csv("output_primary/psm_fixed_stalgrid_post.csv")
Tcave_post_fixedT <- read.csv("output_primary/psm_fixed_T_cave_post.csv")

## temperature forcing ####

itr_cracle_spliced <- read.csv("input_data/Shasta_iTraCE_plus_CRACLE_spliced.csv")
cracle <- read.csv("input_data/CRACLE_MAT_condi_origk.csv")

## precipitation: iTraCE, Lake Surprise ####

# iTraCE all forcings (orig. decadal)
itr_cent <- read.csv("input_data/itrace_lsc_surprise_origdecadal_centennial.csv")
# iTraCE ice_ghg_orb (no meltwater)
itr_gio <- read.csv("input_data/itrace_lsc_surprise_precc_precl_centennial.csv")

prsur <- read.csv("input_data/Lake_surprise_new_clumped_precip_reconstruction.csv")

## AR maps (Fig 6) ####

# SIO-R1 AR event-total precipitation composites (mm):
#   LGM = zonal (W) transport, landfall 36-38 N
#   HS1 = meridional (SSW) transport, landfall 34-36 N
#   anomaly = HS1 - LGM
lgm_r <- rast("input_data/sio_r1_composite_W_36-38.tif")
hs1_r <- rast("input_data/sio_r1_composite_SSW_34-36.tif")
dem_r <- rast("input_data/wna_dem_z5.tif")

states <- ne_states(country = "United States of America", returnclass = "sf")

sites <- read.csv("input_data/site_coordinates.csv")


# RESHAPE DATA ####

## event boxes ####

DO_strat <- DO_strat %>%
  mutate(DO_number = as.character(DO_number)) %>%
  mutate(age_b1950_begin = age_b2k_begin - 50,
         age_b1950_end = age_b2k_end - 50,
         event_name = paste0(event_type, "-", DO_number, ifelse(!is.na(sub_number), sub_number, "")))

main_GIs <- DO_strat %>%
  filter(event_type == "GI") %>%
  group_by(DO_number) %>%
  summarise(age_b1950_begin = max(age_b1950_begin),
            age_b1950_end = min(age_b1950_end))

HS_events <- data.frame(age_b1950_begin = c(18000, 16100, 24500, 30600),
                        age_b1950_end = c(16100, 14700, 23300, 28900),
                        event_name = c("HS 1a", "HS 1b", "HS 2", "HS 3"),
                        event_type = "HS")

LGM_event <- data.frame(age_b1950_begin = c(22000),
                        age_b1950_end = c(20000),
                        event_name = c("LGM"),
                        event_type = "LGM")

GIs_plus_HS <- main_GIs %>%
  mutate(event_name = paste0("GI-", DO_number),
         event_type = "GI") %>%
  select(-DO_number) %>%
  rbind(., HS_events)

mojave_gwd_GIs <- data.frame(age_b1950_begin_gwd = c(28800 - 640, 27580 - 230),
                             age_b1950_end_gwd = c(27580 + 230, 25830 + 220),
                             event_name = c("GI-4", "GI-3"),
                             event_type = c("GI", "GI"),
                             source = "Springer et al., 2015, Mojave GWD")

GIs_plus_HS_MGWD <- GIs_plus_HS %>%
  full_join(., mojave_gwd_GIs, by = c("event_name", "event_type")) %>%
  mutate(age_b1950_begin_gwd = ifelse(is.na(age_b1950_begin_gwd), age_b1950_begin, age_b1950_begin_gwd),
         age_b1950_end_gwd = ifelse(is.na(age_b1950_end_gwd), age_b1950_end, age_b1950_end_gwd))

ngrip <- ngrip %>%
  mutate(age_BP = age_b2k - 50)

## stalagmite data ####

lsc2_df <- full_join(lsc2_ca_df %>% mutate(age_yrs = round(age_yrs, 1)),
                     lsc2_c_o_df %>% mutate(age_yrs = round(age_yrs, 1)),
                     by = c("depth_mm", "age_yrs")) %>%
  arrange(age_yrs) %>%
  mutate(stal_name = "LSC2")

lsc3_df <- full_join(lsc3_ca_df %>% mutate(age_yrs = round(age_yrs, 1)),
                     lsc3_c_o_df %>% mutate(age_yrs = round(age_yrs, 1)),
                     by = c("depth_mm", "age_yrs")) %>%
  arrange(age_yrs) %>%
  mutate(stal_name = "LSC3")

all_df <- rbind(lsc2_df, lsc3_df) %>%
  arrange(desc(depth_mm)) %>%
  rename(age_yrs_copra = age_yrs)

# U-series ages
all_ages <- lsc_ages %>%
  filter(stal_name %in% c("LSC2", "LSC3")) %>%
  select(sample_id, stal_name, depth_mm, age_corr_yr_BP, age_corr_yr_BP_error) %>%
  mutate(stal_name = str_replace_all(stal_name, "LSC", "lsc")) %>%
  arrange(desc(stal_name), desc(depth_mm))

# COPRA models
copra_combined <- rbind(lsc2_copra %>%
                          select(Age_yrBP, Age_25_Quantile, Age_975_Quantile, Depth.from.top_mm) %>%
                          rename(Depth_mm = Depth.from.top_mm) %>%
                          mutate(stal_name = "lsc2"),
                        lsc3_copra %>%
                          select(Age_yrBP, Age_25_Quantile, Age_975_Quantile, Depth_mm) %>%
                          mutate(stal_name = "lsc3")) %>%
  mutate(type = "COPRA")

## model output ####

ca_meas_vs_model_age <- all_df %>%
  filter(!is.na(d44Ca_BSE)) %>%
  mutate(stal_name = str_replace_all(stal_name, "LSC", "lsc")) %>%
  mutate(type = "measurement", parameter = "d44Ca_meas") %>%
  select(sample_id, depth_mm, d44Ca_BSE, stal_name, type, parameter, age_yrs_copra) %>%
  arrange(stal_name, depth_mm) %>%
  left_join(., agedepth, by = c("stal_name", "depth_mm"))

# lsc2 drawn on top
ca_meas_ord <- ca_meas_vs_model_age %>%
  mutate(stal_name = factor(stal_name, levels = c("lsc3", "lsc2")))

# crop model grid to d44Ca-observed depths
dpgrid_cropping_limits <- data.frame(stal_name = c("lsc2", "lsc3"),
                                     min_ca_depth = c(min(lsc2_ca_df$depth_mm), min(lsc3_ca_df$depth_mm)),
                                     max_ca_depth = c(max(lsc2_ca_df$depth_mm), max(lsc3_ca_df$depth_mm)))

stal_post_cropped <- stal_post %>%
  left_join(., dpgrid_cropping_limits, by = "stal_name") %>%
  filter(depth_mm <= max_ca_depth & depth_mm >= min_ca_depth)

## T forcing ####

# reproduce the model's 150-yr bin-averaging
grid_lo <- min(time_grid) - 500
grid_hi <- max(time_grid) + 500

spliced_binned <- itr_cracle_spliced %>%
  mutate(age_calBP = age_ka_BP * 1000,
         source = ifelse(grepl("TraCE", record), "iTraCE", "CRACLE")) %>%
  filter(age_calBP >= grid_lo, age_calBP <= grid_hi) %>%
  mutate(time_ind = sapply(age_calBP, function(a) which.min(abs(time_grid - a)))) %>%
  group_by(time_ind) %>%
  summarise(mat_c  = mean(itrace_scale_MAT),
            source = if (mean(source == "iTraCE") >= 0.5) "iTraCE" else "CRACLE",
            .groups = "drop") %>%
  mutate(age_yrs = time_grid[time_ind])

itr_temp <- spliced_binned %>%
  filter(source == "iTraCE")

cracle_t <- cracle %>%
  rename(age_yrs = ka, mat_c = avg.dif) %>%
  mutate(age_yrs = age_yrs * 1000,
         mat_c = mat_c + cracle_offset,
         source = "CRACLE") %>%
  select(age_yrs, mat_c, stdev, source)

cracle_used   <- cracle_t %>% filter(age_yrs >  cracle_splice_age)
cracle_unused <- cracle_t %>% filter(age_yrs <= cracle_splice_age)

t_forcing <- bind_rows(itr_temp, cracle_t) %>%
  mutate(source = factor(source, levels = c("iTraCE", "CRACLE")))

# CRACLE on the model time grid (S8)
cracle_binned <- cracle_t %>%
  filter(age_yrs >= grid_lo, age_yrs <= grid_hi) %>%
  mutate(time_ind = sapply(age_yrs, function(a) which.min(abs(time_grid - a)))) %>%
  group_by(time_ind) %>%
  summarise(mat_c = mean(mat_c), stdev = mean(stdev), .groups = "drop") %>%
  mutate(age_yrs = time_grid[time_ind])

cracle_binned_used   <- cracle_binned %>% filter(age_yrs >  cracle_splice_age)
cracle_binned_unused <- cracle_binned %>% filter(age_yrs <= cracle_splice_age)

## Fig 5: precipitation anomalies vs LGM ####

# LGM = 20-22 ka; iTraCE ends at 20 ka -> 19.5-20 ka
# HS1 = 14.7-18 ka

model_lgm_mean <- prcp_post %>%
  filter(parameter %in% c("TAP") & age_yrs <= 22000 & age_yrs >= 20000) %>%
  summarise(mean_lgm_prcp = mean(mean))

model_hs1_mean <- prcp_post %>%
  filter(parameter %in% c("TAP") & age_yrs <= 18000 & age_yrs >= 14700) %>%
  summarise(mean_prcp = mean(mean))

lsc_anom <- prcp_post %>%
  mutate(stal_name = "model") %>%
  mutate(mean_anom_lgm = mean - model_lgm_mean$mean_lgm_prcp,
         anom_lci68 = mean - sd - model_lgm_mean$mean_lgm_prcp,
         anom_uci68 = mean + sd - model_lgm_mean$mean_lgm_prcp)

# Lake Surprise clumped
prsur_lgm <- prsur %>%
  filter(intcal13_age >= 20 & intcal13_age <= 22) %>%
  summarise(mean_lgm_prcp = mean(prcp))

prsur_hs1 <- prsur %>%
  filter(intcal13_age >= 14.7 & intcal13_age <= 18) %>%
  summarise(mean_prcp = mean(prcp))

prsur_anom <- prsur %>%
  mutate(intcal13_age = intcal13_age*1000) %>%
  mutate(anom_lgm = prcp - prsur_lgm$mean_lgm_prcp)

# iTraCE all forcings
surprise_itrace <- itr_cent %>%
  filter(site_name == "Lake Surprise")

sur_itr_lgm <- surprise_itrace %>%
  filter(age_yr_bp > 19500) %>%
  summarise(mean_lgm_prcp = mean(precipitation_mm))

sur_itr_hs1 <- surprise_itrace %>%
  filter(age_yr_bp <= 18000 & age_yr_bp >= 14700) %>%
  summarise(mean_prcp = mean(precipitation_mm))

sur_itrace_anom <- surprise_itrace %>%
  mutate(mean_anom_lgm = precipitation_mm - sur_itr_lgm$mean_lgm_prcp)

lsc_itr_cent <- itr_cent %>%
  filter(site_name == "Lake Shasta Caverns")

lsc_itr_cent_lgm <- lsc_itr_cent %>%
  filter(age_yr_bp >= 19500) %>%
  summarise(mean_lgm_prcp = mean(precipitation_mm))

lsc_itr_cent_hs1 <- lsc_itr_cent %>%
  filter(age_yr_bp >= 14700 & age_yr_bp <= 18000) %>%
  summarise(mean_prcp = mean(precipitation_mm))

lsc_itr_cent_anom <- lsc_itr_cent %>%
  mutate(mean_anom_lgm = precipitation_mm - lsc_itr_cent_lgm$mean_lgm_prcp)

# iTraCE ice_ghg_orb
ls_itr_gio <- itr_gio %>%
  filter(site_name == "Lake Surprise")

ls_itr_gio_anom <- ls_itr_gio %>%
  mutate(mean_anom_lgm = total_precip_mm - mean(ls_itr_gio$total_precip_mm[ls_itr_gio$age_yr_bp >= 19500]))

lsc_itr_gio <- itr_gio %>%
  filter(site_name == "Lake Shasta Caverns")

lsc_itr_gio_anom <- lsc_itr_gio %>%
  mutate(mean_anom_lgm = total_precip_mm - mean(lsc_itr_gio$total_precip_mm[lsc_itr_gio$age_yr_bp >= 19500]))

# LS/LSC gradient; Oster 2023 16ka-FWF DJF values (mm/day) from their SI
gradient_nona <- data.frame(window = rep(c("LGM",
                                           "HS1"), 3),
                            age_years = c(21000, 16350,
                                          19750, 16350,
                                          21000, 16000),
                            age_begin = c(22000, 18000,
                                          20000, 18000,
                                          22000, 17000),
                            age_end = c(20000, 14700,
                                        19500, 14700,
                                        20000, 15000),
                            source = rep(c("proxy",
                                           "iTraCE_all_forcings",
                                           "Oster 2023 16ka-FWF"), each = 2),
                            LS_prcp_mm_year = c(prsur_lgm$mean_lgm_prcp,
                                                prsur_hs1$mean_prcp,
                                                sur_itr_lgm$mean_lgm_prcp,
                                                sur_itr_hs1$mean_prcp,
                                                1.4*365,
                                                1.6*365),
                            LSC_prcp_mm_year = c(model_lgm_mean$mean_lgm_prcp,
                                                 model_hs1_mean$mean_prcp,
                                                 lsc_itr_cent_lgm$mean_lgm_prcp,
                                                 lsc_itr_cent_hs1$mean_prcp,
                                                 4.3*365,
                                                 5.1*365)) %>%
  mutate(LS_LSC_ratio = LS_prcp_mm_year/LSC_prcp_mm_year)

## Fig 6: AR maps ####

lgm_df <- as.data.frame(lgm_r, xy = TRUE, na.rm = TRUE) %>%
  rename(p_mm = 3)
hs1_df <- as.data.frame(hs1_r, xy = TRUE, na.rm = TRUE) %>%
  rename(p_mm = 3)
anom_df <- as.data.frame(hs1_r - lgm_r, xy = TRUE, na.rm = TRUE) %>%
  rename(anom_mm = 3)

dem_df <- dem_r %>%
  crop(ext(-125, -115, 33, 48.5)) %>%
  as.data.frame(xy = TRUE, na.rm = TRUE) %>%
  rename(elev_m = 3) %>%
  mutate(elev_m = pmax(elev_m, 0))

states <- states %>%
  st_crop(xmin = -125, xmax = -115, ymin = 33, ymax = 48.5)

sites <- sites %>%
  mutate(lab_lon = lon + ifelse(site_label == "LSC", -0.55, 0.55),
         lab_hjust = ifelse(site_label == "LSC", 1, 0))

## S1, S2: age models ####

# crop to U/Th-anchored depth range per stal (no extrapolation in the figure)
uth_depth_limits <- all_ages %>%
  group_by(stal_name) %>%
  summarise(min_uth_depth = min(depth_mm),
            max_uth_depth = max(depth_mm), .groups = "drop")

agedepth_cropped <- agedepth %>%
  left_join(uth_depth_limits, by = "stal_name") %>%
  filter(depth_mm >= min_uth_depth & depth_mm <= max_uth_depth)

copra_cropped <- copra_combined %>%
  left_join(uth_depth_limits, by = "stal_name") %>%
  filter(Depth_mm >= min_uth_depth & Depth_mm <= max_uth_depth)

# COPRA growth rate: finite difference on adjacent (depth, age) rows;
# value placed at the depth midpoint of each interval.
copra_growth_rate <- copra_cropped %>%
  arrange(stal_name, Depth_mm) %>%
  group_by(stal_name) %>%
  mutate(d_depth = Depth_mm - lag(Depth_mm),
         d_age   = Age_yrBP - lag(Age_yrBP),
         R_mm_yr = d_depth / d_age,
         depth_mid = (Depth_mm + lag(Depth_mm)) / 2) %>%
  ungroup() %>%
  filter(!is.na(R_mm_yr) & d_age > 0) %>%
  mutate(type = "COPRA")

psm_growth_rate <- stal_post %>%
  filter(parameter %in% c("nu_lsc2", "nu_lsc3")) %>%
  left_join(uth_depth_limits, by = "stal_name") %>%
  filter(depth_mm >= min_uth_depth & depth_mm <= max_uth_depth) %>%
  mutate(type = "PSM")

# proxy data on PSM model ages (linear interp between model grid depths)
all_df_model_yrs <- all_df %>%
  mutate(stal_name = str_replace_all(stal_name, "LSC", "lsc")) %>%
  select(sample_id, depth_mm, d44Ca_BSE, d18O, d13C, stal_name, age_yrs_copra) %>%
  arrange(stal_name, depth_mm) %>%
  mutate(depth_mm = round(depth_mm,1)) %>%
  full_join(., agedepth %>% mutate(depth_mm = round(depth_mm,1)), by = c("stal_name", "depth_mm")) %>%
  arrange(stal_name, depth_mm) %>%
  mutate(age_yrs_model_lininterp = na_interpolation(age_yrs, option = "linear"))

# d44Ca on COPRA vs PSM ages
d44ca_age_models <- all_df_model_yrs %>%
  filter(!is.na(d44Ca_BSE)) %>%
  select(stal_name, depth_mm, d44Ca_BSE,age_yrs_copra, age_yrs) %>%
  rename(age_yrs_PSM = age_yrs) %>%
  pivot_longer(cols = c(age_yrs_copra, age_yrs_PSM), names_to = "age_model", values_to = "yrs_BP", names_prefix = "age_yrs_") %>%
  mutate(age_model = str_replace_all(age_model, "copra", "COPRA"))

## S3: f(TAP) prior and posterior curves ####

# priors as in lsc_jags_model.R

set.seed(42)
n_prior <- nrow(f_TAP_scalars_post)
prior_samples <- data.frame(
  a_f            = rtruncnorm_rej(n_prior, 0.70,    0.08,    0.3, 1.0),
  b_f            = rtruncnorm_rej(n_prior, 0.00012, 0.00005, 0,   0.001),
  lambda_weibull = rtruncnorm_rej(n_prior, 250,     50,      50,  Inf),
  s_weibull      = rtruncnorm_rej(n_prior, 2.0,     0.5,     0.5, Inf)
)

TAP_axis <- seq(0, 2500, by = 25)

curves_prior <- sapply(TAP_axis, function(p) {
  compute_f(p, prior_samples$a_f, prior_samples$b_f,
            prior_samples$lambda_weibull, prior_samples$s_weibull)
})
curves_lsc3 <- sapply(TAP_axis, function(p) {
  compute_f(p, f_TAP_scalars_post$a_f_lsc3, f_TAP_scalars_post$b_f_lsc3,
            f_TAP_scalars_post$lambda_weibull, f_TAP_scalars_post$s_weibull)
})
curves_lsc2 <- sapply(TAP_axis, function(p) {
  compute_f(p, f_TAP_scalars_post$a_f_lsc2, f_TAP_scalars_post$b_f_lsc2,
            f_TAP_scalars_post$lambda_weibull, f_TAP_scalars_post$s_weibull)
})

f_TAP_curves <- rbind(
  summarize_curves(curves_prior, TAP_axis, "prior"),
  summarize_curves(curves_lsc2,  TAP_axis, "lsc2"),
  summarize_curves(curves_lsc3,  TAP_axis, "lsc3")
) %>%
  mutate(source = factor(source, levels = c("prior", "lsc2", "lsc3")))

## S6: Rayleigh-only f ####

frayleigh <- all_df %>%
  filter(!is.na(d44Ca_BSE)) %>%
  mutate(rs = d44Ca_BSE/1000+1) %>%
  mutate(f_muhost_mualpha = (rs/(mean_alpha*(mean_hostrock/1000+1)))^(1/(mean_alpha-1)),
         f_minhost_mualpha = (rs/(mean_alpha*(min_hostrock/1000+1)))^(1/(mean_alpha-1))) %>%
  pivot_longer(cols = starts_with("f_"), values_to = "f_rayleigh", names_to = "alpha_hostrock_variant") %>%
  mutate(d44Ca_init = ifelse(alpha_hostrock_variant == "f_muhost_mualpha", mean_hostrock, min_hostrock))

## S7: d13C PCP corrections for three A ####

s7_long <- PCP_corr %>%
  select(age_yrs, stal_name,
         raw   = d13C,
         A_m5  = d13C_init_A5,
         A_m8  = d13C_init_A8,
         A_m11 = d13C_init_A11) %>%
  pivot_longer(cols = c(raw, A_m5, A_m8, A_m11),
               names_to = "series", values_to = "d13C") %>%
  mutate(series = factor(series,
                         levels = c("raw", "A_m5", "A_m8", "A_m11"),
                         labels = c("stalagmite",
                                    "no PCP, A = -5",
                                    "no PCP, A = -8",
                                    "no PCP, A = -11")),
         stal_label = ifelse(stal_name == "lsc2", "LSC2", "LSC3"))

## S8: T-forcing sensitivity runs (LSC3) ####

s8_run_levels    <- c("iTraCE + CRACLE", "CRACLE only")         # left column
s8_run_levels_ft <- c("iTraCE + CRACLE", "Fixed T (6.35 °C)")  # right column

# CRACLE-only run differs from the main run only <= splice age -> cropped there;
# fixed-T run differs across the whole record -> not cropped
s8_tcave <- bind_rows(Tcave_post %>% mutate(run = s8_run_levels[1]),
                      Tcave_post_cracle %>% mutate(run = s8_run_levels[2])) %>%
  filter(run == s8_run_levels[1] | age_yrs <= cracle_splice_age) %>%
  mutate(run = factor(run, levels = s8_run_levels))

s8_tcave_ft <- bind_rows(Tcave_post %>% mutate(run = s8_run_levels_ft[1]),
                         Tcave_post_fixedT %>% mutate(run = s8_run_levels_ft[2])) %>%
  mutate(run = factor(run, levels = s8_run_levels_ft))

s8_params <- c("f_lsc3", "d44Ca_init_lsc3", "eps_corr_lsc3")

s8_stal <- bind_rows(stal_post %>% mutate(run = s8_run_levels[1]),
                     stal_post_cracle %>% mutate(run = s8_run_levels[2])) %>%
  filter(parameter %in% s8_params,
         depth_mm >= min(lsc3_ca_df$depth_mm), depth_mm <= max(lsc3_ca_df$depth_mm)) %>%
  filter(run == s8_run_levels[1] | age_yrs <= cracle_splice_age) %>%
  mutate(run = factor(run, levels = s8_run_levels))

s8_stal_ft <- bind_rows(stal_post %>% mutate(run = s8_run_levels_ft[1]),
                        stal_post_fixedT %>% mutate(run = s8_run_levels_ft[2])) %>%
  filter(parameter %in% s8_params,
         depth_mm >= min(lsc3_ca_df$depth_mm), depth_mm <= max(lsc3_ca_df$depth_mm)) %>%
  mutate(run = factor(run, levels = s8_run_levels_ft))

s8_f       <- s8_stal %>% filter(parameter == "f_lsc3")
s8_init    <- s8_stal %>% filter(parameter == "d44Ca_init_lsc3")
s8_e       <- s8_stal %>% filter(parameter == "eps_corr_lsc3")
s8_f_ft    <- s8_stal_ft %>% filter(parameter == "f_lsc3")
s8_init_ft <- s8_stal_ft %>% filter(parameter == "d44Ca_init_lsc3")
s8_e_ft    <- s8_stal_ft %>% filter(parameter == "eps_corr_lsc3")

init_refs <- modern_ref_values %>% filter(parameter == "d44Ca_init")
e_refs    <- modern_ref_values %>% filter(parameter == "eps_corr")




# MAIN TEXT FIGURES ####

## Figure 2: LSC proxy data + comparative paleoclimate data ####

### d18O ####

f2_d18o <- all_df %>%
  filter(!is.na(d18O)) %>%
  mutate(stal_name = factor(stal_name, levels = c("LSC3", "LSC2"))) %>%
  ggplot(., aes(x = age_yrs_copra, y = d18O, color = stal_name))+
  geom_rect(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd, xmin = age_b1950_end_gwd,
                ymin = -Inf, ymax = Inf, fill = event_type), alpha = alpha_events, lty = 0, color = NA)+
  geom_vline(xintercept = 16100,  color = event_colors[2], lwd = HS1_lwd, lty = 2, alpha = 0.6)+
  ggrepel::geom_text_repel(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
                           aes(x = (age_b1950_begin_gwd+age_b1950_end_gwd)/2,
                               y = -8, label = event_name, color = event_type),
                           size = 3,  min.segment.length = 0.5, direction = "y", hjust = 0.5,
                           box.padding = 0.1, force = 0.8, seed = 7)+
  scale_fill_manual(values = event_colors, name = "", guide = "none")+
  scale_color_manual(values = c(event_colors[1], event_colors[2], event_colors[1], event_colors[2]), name = "", guide = "none")+
  ggnewscale::new_scale_color()+
  ggnewscale::new_scale_fill()+
  geom_line(alpha = 1, lwd = 0.8, aes(color = stal_name))+
  labs(x = "Age (years BP)", y = olab_vpdb)+
  theme(legend.position = "")+
  theme(axis.line.y = element_blank(), axis.text.x = element_blank(),
        axis.ticks.y = element_line(), plot.tag = element_text(color = proxypal[4]))+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(limits = c(-10.5, -7.8), breaks = seq(-10.5, -8, 0.5))+
  scale_color_manual(values = c(proxypal[4], proxypal[1]))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf,
           color = "black", size = f2_border_size_l)


### 230Th/U ages ####

f2_stal_ages <- all_ages %>%
  mutate(stal_name = factor(stal_name, levels = c("lsc3", "lsc2"))) %>%
  ggplot(., aes(x = age_corr_yr_BP, y = as.factor(stal_name), color = stal_name))+
  geom_rect(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd, xmin = age_b1950_end_gwd,
                ymin = -Inf, ymax = Inf, fill = event_type), alpha = alpha_events, lty = 0)+
  geom_vline(xintercept = 16100,  color = event_colors[2], lwd = HS1_lwd, lty = 2, alpha = 0.6)+
  scale_fill_manual(values = event_colors, name = "", guide = "none")+
  new_scale_fill() + # start a new scale
  geom_errorbar(aes(xmin = age_corr_yr_BP - age_corr_yr_BP_error,
                    xmax = age_corr_yr_BP + age_corr_yr_BP_error),
                height = 0, lwd = 0.8,
                position = position_jitter(height = 0.25, seed = 7))+
  geom_point(shape = 21,
             color = "black",
             aes(fill = stal_name),
             size = f2_point_size,
             position = position_jitter(height = 0.25, seed = 7))+
  scale_color_manual(values = c(proxypal[4], proxypal[1]))+
  scale_fill_manual(values = c(proxypal[4], proxypal[1]))+
  theme(legend.position = "")+
  labs(x = "Age (years BP)")+
  theme(axis.text = element_blank(), axis.title.y = element_blank(),
        panel.grid.major.y = element_blank(), plot.tag = element_text(color = proxypal[1]))+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  annotate("text", x = tag_x, y = 2, label = "U/Th ages", hjust = tag_hjust, size = 4, vjust = 0, color = "black")

### d13C ####

f2_d13c <- all_df %>%
  filter(!is.na(d13C)) %>%
  mutate(stal_name = factor(stal_name, levels = c("LSC3", "LSC2"))) %>%
  ggplot(., aes(x = age_yrs_copra, y = d13C, color = stal_name))+
  geom_rect(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd, xmin = age_b1950_end_gwd,
                ymin = -Inf, ymax = Inf, fill = event_type), alpha = alpha_events, lty = 0)+
  geom_vline(xintercept = 16100,  color = event_colors[2], lwd = HS1_lwd, lty = 2, alpha = 0.6)+
  scale_fill_manual(values = event_colors, name = "", guide = "none")+
  geom_line(alpha = 1, lwd = 0.8)+
  labs(x = "Age (years BP)", y = clab)+
  theme(legend.position = "")+
  theme(axis.line.y = element_blank(), axis.text.x = element_blank(),
        axis.ticks.y = element_line(), plot.tag = element_text(color = proxypal[8]),
        plot.margin = margin(0, 0.5, -1.5, 0.5, unit = "cm"))+
  scale_y_continuous(position = "right")+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_color_manual(values = c(proxypal[8], proxypal[12]))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### d44Ca ####

f2_d44ca <- all_df %>%
  filter(!is.na(d44Ca_BSE)) %>%
  mutate(stal_name = factor(stal_name, levels = c("LSC3", "LSC2"))) %>%
  ggplot(., aes(x = age_yrs_copra, y = d44Ca_BSE, color = stal_name))+
  geom_rect(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd, xmin = age_b1950_end_gwd,
                ymin = -Inf, ymax = Inf, fill = event_type), alpha = alpha_events, lty = 0)+
  geom_vline(xintercept = 16100,  color = event_colors[2], lwd = HS1_lwd, lty = 2, alpha = 0.6)+
  scale_fill_manual(values = event_colors, name = "", guide = "none")+
  new_scale_fill() + # start a new scale
  geom_line(alpha = 1, lwd = 0.8)+
  geom_errorbar(aes(ymin = d44Ca_BSE - 0.07, ymax = d44Ca_BSE + 0.07))+
  geom_point(shape = 21, aes(fill = stal_name), size = f2_point_size, color = "black")+
  labs(x = "Age (years BP)", y = ca_ylab)+
  theme(legend.position = "")+
  theme(axis.line.y = element_blank(), axis.text.x = element_blank(),
        axis.ticks.y = element_line(), plot.tag = element_text(color = ca_colpal[2]),
        plot.margin = margin(-0.8, 0.5, -1, 0.5, unit = "cm"))+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(limits = c(-1.151, -0.37), breaks = c(-1, -0.8, -0.6, -0.4))+
  scale_color_manual(values = rev(ca_colpal))+
  scale_fill_manual(values = rev(ca_colpal))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### NGRIP + Mojave GWD ####

f2_ngrip <- ggplot(ngrip, aes(x = age_BP, y = d18O_permil))+
  # ----------------- BG boxes ---
  geom_rect(data = GIs_plus_HS, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin,
                xmin = age_b1950_end,
                ymin = -Inf,
                ymax = -36,
                fill = event_type),
            alpha = alpha_events,
            lty = 0)+
  geom_rect(data = GIs_plus_HS[!GIs_plus_HS$event_name %in% c("GI-3", "GI-4"),],
            inherit.aes = FALSE,
            aes(xmax = age_b1950_begin,
                xmin = age_b1950_end,
                ymin = -36,
                ymax = -35,
                fill = event_type),
            alpha = alpha_events,
            lty = 0)+
  geom_rect(data = GIs_plus_HS_MGWD,
            inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd,
                xmin = age_b1950_end_gwd,
                ymin = -35,
                ymax = Inf,
                fill = event_type),
            alpha = alpha_events,
            lty = 0)+
  geom_vline(xintercept = 16100,  color = event_colors[2], lwd = HS1_lwd, lty = 2, alpha = 0.6)+
  # ----------------- Box connectors ---
  geom_segment(data = GIs_plus_HS_MGWD,
               aes(x = age_b1950_begin_gwd,
                   xend = age_b1950_begin,
                   y = -35, yend = -36,
                color = event_type,
                lty = source),
                lwd = 0.7)+
  geom_segment(data = GIs_plus_HS_MGWD,
               aes(x = age_b1950_end_gwd,
                   xend = age_b1950_end,
                   y = -35, yend = -36,
                color = event_type,
                lty = source),
               lwd = 0.7)+
  # ----------------- Box aesthetics ---
  scale_fill_manual(values = event_colors, name = "", guide = "none")+
  scale_color_manual(values = event_colors, name = "", guide = "none")+
  scale_linetype_manual(values = c(3,0), guide = "none")+
  # ----------------- NGRIP ---
  geom_line()+
  geom_errorbar(data = mojave, aes(xmin = (Age_cal_ka_BP - Age_cal_2sigma)*1000,
                    xmax = (Age_cal_ka_BP + Age_cal_2sigma)*1000,
                    y = -35, x = Age_cal_ka_BP*1000),
                height = 0, lwd = 0.8, position = position_jitter(height = 0.2, seed = 73), alpha = 0.7, inherit.aes = FALSE)+
  # ----------------- Mojave GWD ---
  geom_point(data = mojave, aes(x = Age_cal_ka_BP*1000, y = -35), position = position_jitter(height = 0.2, seed = 73),
             size = f2_point_size, alpha = 0.7, shape = 21, fill = "white", color = "black")+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  # ----------------- Axes ---
  scale_y_continuous(limits = c(-45, -34), breaks = c(-44, -40, -36), position = "right")+
  labs(x = "Age (years BP)", y = olab_vsmow)+
  # ----------------- Panel borders ---
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  # ----------------- Theme ---
  theme(axis.line.x = element_line(size = 0.4), axis.ticks.x = element_line(),
        axis.ticks.y = element_line())+
  # ----------------- Text annotations ---
  annotate("text", x = tag_x, y = -34.3, label = "Mojave GWD", hjust = tag_hjust, size = 4, vjust = -0.05)+
  annotate("text", x = tag_x + 1000, y = -38, label = "NGRIP", hjust = tag_hjust, size = 4, vjust = 0)

### combine F2 panels ####

f2_spacer <- -0.09
f2_spacer_m <- -0.12
f2_spacer_s <- -0.06

f2 <- f2_d18o / plot_spacer() /
  f2_stal_ages /
  plot_spacer() / f2_d13c /
  plot_spacer()/ f2_d44ca /
  plot_spacer() / f2_ngrip +
  plot_layout(heights = c(1, f2_spacer_m, #d18O
                          0.2,f2_spacer, #U/Th
                          1, f2_spacer_s, #d13C
                          1, f2_spacer, #d44Ca
                          1), #ngrip
              axes = "collect")+
  plot_annotation(tag_levels = c("A", "B", "C", "D")) &
  theme(plot.tag = element_text(color = "black"),
        plot.tag.position = c(0.095, 0.925))


ggsave(paste0(out_path, "Figure_2.png"),
       f2,
       width = fig_width_dc,
       height = fig_height_fullpage,
       units = "mm",
       dpi = fig_dpi)


## Figure 3: PSM output; T, prcp, f, d44Ca_init, eps_corr, growth rate, d44Ca ####

### MAT ####

f3_T <- ggplot(t_forcing, aes(x = age_yrs, y = mat_c, color = source)) +
  geom_ribbon(data = cracle_used,
              aes(x = age_yrs, ymin = mat_c - stdev, ymax = mat_c + stdev),
              fill = tpal[["CRACLE"]], alpha = 0.18, color = NA, inherit.aes = FALSE) +
  geom_line(data = filter(t_forcing, source == "iTraCE"),
            alpha = 1, lwd = 0.9) +
  geom_line(data = cracle_used, lwd = 0.9, alpha = 1) +
  geom_line(data = cracle_unused, lwd = 0.9, alpha = 0.8, linetype = "dotted") +
  scale_color_manual(values = tpal, name = "", guide = "none") +
  labs(x = "Age (years BP)", y = mat_lab) +
  theme(legend.position = "",
        axis.line.y = element_blank(),
        axis.ticks.x = element_line(),
        axis.ticks.y = element_line(),
        axis.text.y.right = element_text(color = tpal[["CRACLE"]]),
        axis.title.y.right = element_text(color = tpal[["CRACLE"]]),
        axis.ticks.y.right = element_line(color = tpal[["CRACLE"]])) +
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full) +
  scale_y_continuous(limits = c(t_ymin, t_ymax),
                     breaks = seq(2, 10, 2),
                     expand = expansion(mult = c(0.01, 0.01)),
                     sec.axis = sec_axis(~ . - cracle_offset,
                                         name = expression("CRACLE anomaly ("*degree*"C)"),
                                         breaks = seq(-6, 2, 2))) +
  annotate("text", x = tag_x, y = t_ymax - 0.3, label = "iTraCE",
           hjust = tag_hjust, vjust = 1, size = 4, color = tpal[["iTraCE"]]) +
  annotate("text", x = xlim_t_full[2], y = 9.6, label = "CRACLE",
           hjust = 1, vjust = 1, size = 4, color = tpal[["CRACLE"]]) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### TAP ####

f3_prcp <-  prcp_post %>%
  mutate(stal_name = "precipitation") %>%
  ggplot(., aes(x = age_yrs, y = mean, color = stal_name))+
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd, fill = stal_name),
              alpha = 0.45, color = NA)+
  geom_line(lwd = 1)+
  scale_color_manual(values = prpal, name = "")+
  scale_fill_manual(values = prpal, name = "")+
  labs(x = "Age (years BP)", y = "Annual precipitation (mm/year)")+
  theme(legend.position = "")+
  theme(axis.line.y = element_blank(), axis.text.x = element_blank(),
        axis.ticks.y = element_line())+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(breaks = seq(400, 1800, by = 400))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)
# no top border: T panel sits above prcp in Fig 3

### f ####

f3_f <- stal_post_cropped %>%
  filter(parameter %in% c("f_lsc3", "f_lsc2")) %>%
  ggplot(., aes(x = age_yrs, y = mean, color = stal_name))+
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd,
                  fill = stal_name),  color = NA, alpha = 0.45)+
  geom_line(lwd = 1)+
  geom_line(aes(alpha = stal_name), lwd = 1)+
  scale_color_manual(values = fpal, name = "")+
  scale_fill_manual(values = fpal, name = "")+
  scale_alpha_manual(values = c(1,0), name = "")+
  labs(x = "Age (years BP)", y = f_lab)+
  theme(legend.position = "")+
  theme(axis.line.y = element_blank(), axis.text.x = element_blank(),
        axis.ticks.y = element_line())+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(n.breaks = 6, position = "right")+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### d44Ca_init ####

f3_init <- stal_post_cropped %>%
  filter(parameter %in% c("d44Ca_init_lsc2", "d44Ca_init_lsc3")) %>%
  mutate(parameter = str_remove_all(parameter, "_lsc[0-9]")) %>%
  left_join(., modern_ref_values, by = "parameter") %>%
  ggplot(., aes(x = age_yrs, y = mean, color = interaction(stal_name, parameter, sep=':'),
                fill = interaction(stal_name, parameter, sep=':')))+
  geom_hline(aes(yintercept = ref_mean, color = interaction(stal_name, parameter, sep=':')),
             lty = 4, lwd = 0.7)+
  geom_hline(aes(yintercept = ref_min, color = interaction(stal_name, parameter, sep=':')),
             lty = 2, lwd = 0.7)+
  geom_hline(aes(yintercept = ref_max, color = interaction(stal_name, parameter, sep=':')),
             lty = 2, lwd = 0.7)+
  geom_line(lwd = 1)+
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.5, color = NA)+
  geom_line(aes(alpha = stal_name), lwd = 1)+
  theme(axis.line.y = element_blank(), axis.text.x = element_blank(),
        axis.ticks.y = element_line())+
  scale_color_manual(values = ca_init_pal, name = "")+
  scale_fill_manual(values = ca_init_pal, name = "")+
  scale_alpha_manual(values = c(1,0), name = "")+
  theme(legend.position = "")+
  labs(x = "Age (years BP)", y = d44ca_init_lab)+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### eps_corr ####

f3_ecorr <- stal_post_cropped %>%
  filter(parameter %in% c("eps_corr_lsc2", "eps_corr_lsc3")) %>%
  mutate(parameter = str_remove_all(parameter, "_lsc[0-9]")) %>%
  left_join(., modern_ref_values, by = "parameter") %>%
  ggplot(., aes(x = age_yrs, y = mean, color = interaction(stal_name, parameter, sep=':'),
                fill = interaction(stal_name, parameter, sep=':')))+
  geom_hline(aes(yintercept = ref_mean, color = interaction(stal_name, parameter, sep=':')),
             lty = 4, lwd = 0.7)+
  geom_hline(aes(yintercept = ref_min, color = interaction(stal_name, parameter, sep=':')),
             lty = 2, lwd = 0.7)+
  geom_hline(aes(yintercept = ref_max, color = interaction(stal_name, parameter, sep=':')),
             lty = 2, lwd = 0.7)+
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.5, color = NA)+
  geom_line(lwd = 1)+
  geom_line(aes(alpha = stal_name), lwd = 1)+
  scale_color_manual(values = Dcorr_pal, name = "")+
  scale_fill_manual(values = Dcorr_pal, name = "")+
  scale_alpha_manual(values = c(1,0), name = "")+
  theme(axis.line.y = element_blank(), axis.text.x = element_blank(),
        axis.ticks.y = element_line())+
  theme(legend.position = "")+
  labs(x = "Age (years BP)", y = e_corr_lab)+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(position = "right")+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### growth rate ####

f3_R <- stal_post_cropped %>%
  filter(parameter %in% c("nu_lsc2", "nu_lsc3")) %>%
  mutate(parameter = str_remove_all(parameter, "_lsc[0-9]")) %>%
  ggplot(., aes(x = age_yrs, y = mean, color = interaction(stal_name, parameter, sep=':'),
                fill = interaction(stal_name, parameter, sep=':')))+
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.5, color = NA)+
  geom_line(lwd = 1)+
  geom_line(aes(alpha = stal_name), lwd = 1)+
  scale_color_manual(values = R_pal, name = "")+
  scale_fill_manual(values = R_pal, name = "")+
  scale_alpha_manual(values = c(1,0), name = "")+
  theme(axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.y = element_line())+
  theme(legend.position = "")+
  labs(x = "Age (years BP)", y = "Growth rate (mm/year)")+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### d44Ca measured vs model ####

f3_ca <- stal_post_cropped %>%
  filter(parameter %in% c("d44Ca_stal_lsc2", "d44Ca_stal_lsc3")) %>%
  mutate(parameter = str_remove_all(parameter, "_lsc[0-9]")) %>%
  mutate(stal_name = factor(stal_name, levels = c("lsc3", "lsc2"))) %>%
  ggplot(.)+
  geom_ribbon(aes(x = age_yrs, ymin = mean - sd, ymax = mean + sd,
                  fill = interaction(stal_name, parameter, sep=':')), alpha = 0.45)+
  geom_errorbar(data = ca_meas_ord,
                aes(x = age_yrs, ymin = d44Ca_BSE - 0.07, ymax = d44Ca_BSE + 0.07,
                    color = interaction(stal_name, parameter, sep=':')))+
  geom_line(data = ca_meas_ord, aes(x = age_yrs, y = d44Ca_BSE,
                                    color = interaction(stal_name, parameter, sep=':')),
            lwd = 1, alpha = 1)+
  geom_line(data = ca_meas_ord, aes(x = age_yrs, y = d44Ca_BSE,
                                    color = interaction(stal_name, parameter, sep=':'),
                                    alpha = interaction(stal_name, parameter, sep=':')),
            lwd = 1)+
  geom_point(data = ca_meas_ord, aes(x = age_yrs, y = d44Ca_BSE,
                                     fill = interaction(stal_name, parameter, sep=':')),
             size = 2, shape = 21)+
  scale_color_manual(values = c("lsc2:d44Ca_meas" = ca_colpal[1],
                                "lsc3:d44Ca_meas" = ca_colpal[2]), name = "")+
  scale_alpha_manual(values = c(0, 1), name = "")+
  scale_fill_manual(values = ca_fillpal, name = "")+
  labs(x = "Age (years BP)", y = ca_ylab)+
  theme(legend.position = "")+
  theme(axis.line.y = element_blank(), axis.ticks.y = element_line())+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(position = "right")+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### combine F3 panels ####

f3_spheight <- -0.2

f3 <- (f3_T + theme(axis.text.x = element_blank(),
                    axis.title.x = element_blank(),
                    axis.ticks.x = element_blank())+
         annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf,
                  color = "black", size = f2_border_size_r)) /
  plot_spacer()/
  f3_prcp /
  plot_spacer()/
  f3_f /
  plot_spacer()/
  f3_init /
  plot_spacer()/
  f3_ecorr /
  plot_spacer()/
  f3_R /
  plot_spacer()/
  (f3_ca +
     theme(axis.line.x = element_line()) +
     annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf,
              color = "black", size = f2_border_size_l)) +
  plot_layout(axes = "collect_x", axis_titles = "collect_x",
              heights = c(1, f3_spheight,
                          1, f3_spheight,
                          1, f3_spheight,
                          1, f3_spheight,
                          1, f3_spheight,
                          1, f3_spheight,
                          1))+
  plot_annotation(tag_levels = c("A", "B", "C", "D")) &
  theme(plot.tag = element_text(color = "black"),
        plot.tag.position = c(0.095, 0.925))


ggsave(paste0(out_path, "Figure_3.png"),
       f3,
       width = fig_width_dc,
       height = fig_height_fullpage * 7/6,
       units = "mm",
       dpi = fig_dpi)


## Figure 4: PCP corrections ####

### d18O ####

f4_d18o <- PCP_corr %>%
  mutate(stal_name = factor(stal_name, levels = c("lsc3", "lsc2"))) %>%
  ggplot(.)+
  labs(x = "Age (years BP)", y = olab_vpdb)+
  theme(legend.position = "")+
  geom_rect(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd, xmin = age_b1950_end_gwd,
                ymin = -Inf, ymax = Inf, fill = event_type), alpha = alpha_events, lty = 0, color = NA)+
  geom_vline(xintercept = 16100,  color = event_colors[2], lwd = HS1_lwd, lty = 2, alpha = 0.6)+
  ggrepel::geom_text_repel(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
                           aes(x = (age_b1950_begin_gwd+age_b1950_end_gwd)/2,
                               y = -8, label = event_name, color = event_type),
                           size = 3,  min.segment.length = 0.5, direction = "y", hjust = 0.5,
                           box.padding = 0.1, force = 0.8, seed = 7)+
  scale_fill_manual(values = event_colors, name = "", guide = "none")+
  scale_color_manual(values = c(event_colors[1], event_colors[2], event_colors[1], event_colors[2]), name = "", guide = "none")+
  ggnewscale::new_scale_color()+
  ggnewscale::new_scale_fill()+
  geom_ribbon(aes(x = age_yrs, ymin = d18O_init_sdl, ymax = d18O_init_sdu, fill = stal_name, color = stal_name, alpha = stal_name),  lty = 0)+
  geom_line(aes(x = age_yrs, y = d18O_init, color = stal_name), lwd = 0.3, alpha = 0.5, lty = 1)+
  geom_line(aes(x = age_yrs, y = d18O, color = stal_name), lwd = 0.8)+
  scale_fill_manual(values = c(proxypal[4], proxypal[1]))+
  scale_alpha_manual(values = c("lsc2" = 0.5,
                                "lsc3" = 0.6),
                     name = "", guide = "none")+
  scale_color_manual(values = c(proxypal[4], proxypal[1]))+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(breaks = seq(-13.5, -8, 0.5))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  theme(strip.background = element_blank(),
        strip.text = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.border = element_blank(),
        axis.line.y = element_blank(),
        axis.ticks.y = element_line()
  )

### d13C ####

f4_d13c <- PCP_corr %>%
  mutate(stal_name = factor(stal_name, levels = c("lsc3", "lsc2"))) %>%
  ggplot(.)+
  geom_rect(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd, xmin = age_b1950_end_gwd,
                ymin = -Inf, ymax = Inf, fill = event_type), alpha = alpha_events, lty = 0, color = NA)+
  geom_vline(xintercept = 16100,  color = event_colors[2], lwd = HS1_lwd, lty = 2, alpha = 0.6)+
  scale_fill_manual(values = event_colors, name = "", guide = "none")+
  ggnewscale::new_scale_fill()+
  labs(x = "Age (years BP)", y = clab)+
  theme(legend.position = "")+
  geom_ribbon(aes(x = age_yrs, ymax = d13C_init_A8_sdu, ymin = d13C_init_A8_sdl, fill = stal_name, alpha = stal_name))+
  geom_line(aes(x = age_yrs, y = d13C_init_A8, color = stal_name), lwd = 0.3, alpha = 0.5, lty = 1)+
  geom_line(lwd = 0.8, aes(x = age_yrs, y = d13C, color = stal_name))+
  scale_alpha_manual(values = c("lsc2" = 0.5,
                                "lsc3" = 0.6), name = "", guide = "none")+
  scale_color_manual(values = c("lsc2" = proxypal[12],
                                "lsc3" = proxypal[8]),
                     name = "")+
  scale_fill_manual(values = c("lsc2" = proxypal[12],
                               "lsc3" = proxypal[8]),
                    name = "")+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(position = "right", breaks = seq(-13, -2, 1))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  theme(strip.background = element_blank(),
        strip.text = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.border = element_blank(),
        axis.line.y = element_blank(),
        axis.ticks.y = element_line()
  )

### prcp ####

f4_prcp <-  prcp_post %>%
  mutate(stal_name = "model") %>%
  ggplot(., aes(x = age_yrs, y = mean, color = stal_name))+
  geom_rect(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd, xmin = age_b1950_end_gwd,
                ymin = -Inf, ymax = Inf, fill = event_type), alpha = alpha_events, lty = 0, color = NA)+
  geom_vline(xintercept = 16100,  color = event_colors[2], lwd = HS1_lwd, lty = 2, alpha = 0.6)+
  scale_fill_manual(values = event_colors, name = "", guide = "none")+
  # start a new scale
  new_scale_fill() +
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd, fill = stal_name),
              alpha = 0.45, color = NA)+
  geom_line(lwd = 1)+
  # scales
  scale_color_manual(values = prpal, name = "")+
  scale_fill_manual(values = prpal, name = "")+
  labs(x = "Age (years BP)", y = "Annual precipitation (mm/year)")+
  theme(legend.position = "")+
  theme(axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line())+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full)+
  scale_y_continuous(breaks = seq(400, 1800, by = 400))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

### MAT ####

f4_T <- ggplot(t_forcing, aes(x = age_yrs, y = mat_c, color = source)) +
  geom_rect(data = GIs_plus_HS_MGWD, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin_gwd, xmin = age_b1950_end_gwd,
                ymin = -Inf, ymax = Inf, fill = event_type),
            alpha = alpha_events, lty = 0, color = NA) +
  geom_vline(xintercept = 16100, color = event_colors[2],
             lwd = HS1_lwd, lty = 2, alpha = 0.6) +
  scale_fill_manual(values = event_colors, name = "", guide = "none") +
  new_scale_fill() +
  geom_ribbon(data = cracle_t,
              aes(x = age_yrs, ymin = mat_c - stdev, ymax = mat_c + stdev),
              fill = tpal[["CRACLE"]], alpha = 0.18, color = NA, inherit.aes = FALSE) +
  geom_line(data = filter(t_forcing, source == "iTraCE"),
            alpha = 1, lwd = 0.9) +
  geom_line(data = cracle_t, lwd = 0.6, alpha = 1) +
  scale_color_manual(values = tpal, name = "", guide = "none") +
  labs(x = "Age (years BP)", y = mat_lab) +
  theme(legend.position = "",
        axis.line.y = element_blank(),
        axis.ticks.x = element_line(),
        axis.ticks.y = element_line(),
        axis.text.y.right = element_text(color = tpal[["CRACLE"]]),
        axis.title.y.right = element_text(color = tpal[["CRACLE"]]),
        axis.ticks.y.right = element_line(color = tpal[["CRACLE"]])) +
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full) +
  scale_y_continuous(limits = c(t_ymin, t_ymax),
                     breaks = seq(2, 10, 2),
                     expand = expansion(mult = c(0.01, 0.01)),
                     sec.axis = sec_axis(~ . - cracle_offset,
                                         name = expression("CRACLE anomaly ("*degree*"C)"),
                                         breaks = seq(-6, 2, 2))) +
  annotate("text", x = tag_x, y = t_ymax - 0.3, label = "iTraCE",
           hjust = tag_hjust, vjust = 1, size = 4, color = tpal[["iTraCE"]]) +
  annotate("text", x = xlim_t_full[2], y = 9.6, label = "CRACLE",
           hjust = 1, vjust = 1, size = 4, color = tpal[["CRACLE"]]) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r) +
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf,
           color = "black", size = f2_border_size_l)

### combine F4 panels ####

f4_spheight <- -0.115

f4 <- f4_d18o / plot_spacer() /
  f4_d13c / plot_spacer()/
  f4_prcp / plot_spacer() /
  f4_T +
  plot_layout(heights = c(1, f4_spheight, 1, f4_spheight, 1, f4_spheight, 1), axes = "collect")+
  plot_annotation(tag_levels = c("A", "B", "C", "D")) &
  theme(plot.tag = element_text(color = "black"),
        plot.tag.position = c(0.095, 0.925))


ggsave(paste0(out_path, "Figure_4.png"),
       f4,
       width = fig_width_dc,
       height = fig_height_fullpage,
       units = "mm",
       dpi = fig_dpi)


## Figure 5: prcp anomaly LGM vs HS1 + LS/LSC gradient ####

### LSC ####

f5_lsc <- lsc_anom %>%
  ggplot(., aes(x = age_yrs, y = mean_anom_lgm, color = stal_name))+
  geom_rect(data = HS_events, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin,xmin = age_b1950_end, ymin = -Inf,ymax = Inf,
                fill = event_type), alpha = alpha_events,lty = 0)+
  geom_rect(data = LGM_event, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin,xmin = age_b1950_end, ymin = -Inf,ymax = Inf,
                fill = event_type), alpha = alpha_events - 0.1,lty = 0)+
  # ----------------- Box aesthetics ---
  scale_fill_manual(values = c(event_colors[2], "antiquewhite4"), name = "", guide = "none")+
  scale_linetype_manual(values = c(3,0), guide = "none")+
  # start a new scale
  new_scale_fill() +
  geom_ribbon(aes(ymin = anom_lci68, ymax = anom_uci68, fill = stal_name),
              alpha = 0.4, color = NA)+
  geom_line(lwd = 1)+
  # itrace data
  geom_line(data = lsc_itr_cent_anom, aes(x = age_yr_bp, y = mean_anom_lgm), color = col_itrace, alpha = 0.8, lwd = 0.8)+
  geom_line(data = lsc_itr_gio_anom, aes(x = age_yr_bp, y = mean_anom_lgm), color = "darkgrey", alpha = 1, lwd = 0.9)+
  #oster 2023 data
  annotate("segment", x = 15000, xend = 17000, y = 296, lwd = 2, color = oster_pal[["16ka-FWF"]], alpha = 0.8)+
  annotate("segment", x = 15000, xend = 17000, y = 40, lwd = 2, color = oster_pal[["16ka"]], alpha = 0.8)+
  # scales
  scale_color_manual(values = prpal, name = "")+
  scale_fill_manual(values = prpal, name = "")+
  theme(legend.position = "")+
  theme(axis.line.y = element_blank(), axis.text.x = element_blank(),
        plot.tag.position = c(0.09, 0.93))+
  scale_x_continuous(limits = xlim_lgm_anom, n.breaks = xbreaks_lgm)+
  scale_y_continuous(limits = c(-600, 1200), breaks = seq(-600, 1200, by = 300),
                     labels = scales::label_number(style_positive = c("plus"), big.mark = ""))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  labs(x = "Age (years BP)", y = "HS1-LGM precipitation (mm/year)")+
  annotate("text", x = 10500, y = 1150, label = "LSC - Lake Shasta Caverns", hjust = 0, size = 4, color = prpal)+
  annotate("text", x = 10900, y = 80, label = "iTraCE all forcings", hjust = 0.3, size = 3, color = col_itrace, fontface = "bold")+
  annotate("text", x = 11100, y = -300, label = "iTraCE no meltwater", hjust = 0.3, size = 3, color = "darkgrey", fontface = "bold")+
  annotate("text", x = 15000, y = -100, label = "Oster 16ka", hjust = 0, size = 3, color = oster_pal[["16ka"]], fontface = "bold")+
  annotate("text", x = 15000, y = 360, label = "Oster 16ka-FWF", hjust = 0, size = 3, color = oster_pal[["16ka-FWF"]], fontface = "bold")+
  annotate("text", x = 16350, y = 1200, label = "HS1", hjust = 0.5, size = 2.5, color = event_colors[2], fontface = "bold")+
  annotate("text", x = 21000, y = 1200, label = "LGM", hjust = 0.5, size = 2.5, color = "antiquewhite4", fontface = "bold")

### Lake Surprise ####

f5_ls <- prsur_anom %>%
  ggplot(., aes(x = intcal13_age , y = anom_lgm))+
  # ----------------- BG boxes ---
  geom_rect(data = HS_events, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin,xmin = age_b1950_end, ymin = -Inf,ymax = Inf,
                fill = event_type), alpha = alpha_events,lty = 0)+
  geom_rect(data = LGM_event, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin,xmin = age_b1950_end, ymin = -Inf,ymax = Inf,
                fill = event_type), alpha = alpha_events - 0.1,lty = 0)+
  # ----------------- Box aesthetics ---
  scale_fill_manual(values = c(event_colors[2], "antiquewhite4"), name = "", guide = "none")+
  scale_linetype_manual(values = c(3,0), guide = "none")+
  # itrace data
  geom_line(data = sur_itrace_anom, aes(x = age_yr_bp, y = mean_anom_lgm), color = col_itrace, alpha = 0.8, lwd = 0.9)+
  geom_line(data = ls_itr_gio_anom, aes(x = age_yr_bp, y = mean_anom_lgm), color = "darkgrey", alpha = 1, lwd = 0.9)+
  #oster 2023 data
  annotate("segment", x = 15000, xend = 17000, y = 51, lwd = 2, color = oster_pal[["16ka"]], alpha = 0.8)+
  annotate("segment", x = 15000, xend = 17000, y = -22, lwd = 2, color = oster_pal[["16ka-FWF"]], alpha = 0.8)+
  # proxy data
  geom_errorbar(aes(xmin = cal_2sigmin*1000 , xmax = cal2sig_max*1000 , y = anom_lgm),
                height = 0, color = surprise_color, lwd = 1)+
  geom_point(shape = 24, color = "black", fill = surprise_color, size = (f2_point_size+1))+
  scale_x_continuous(limits = xlim_lgm_anom, n.breaks = xbreaks_lgm)+
  scale_y_continuous(limits = c(-400, 700), breaks = seq(-600, 1200, by = 300),
                     labels = scales::label_number(style_positive = c("plus"), big.mark = ""))+
  theme(axis.ticks = element_line(), plot.margin = margin(-0.01, 0,0,0),
        plot.tag.position = c(0.09, 0.89))+
  # ----------------- Panel borders ---
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  labs(x = "Age (years BP)", y = "HS1-LGM precipitation (mm/year)")+
  annotate("text", x = 10500, y = 600, label = "LS - Lake Surprise", hjust = 0, size = 4, color = surprise_color)+
  geom_hline(yintercept = 699, lwd = 0.5, color = "grey")

### LS/LSC gradient ####

f5_grad <- ggplot(gradient_nona, aes(x = age_years, y = LS_LSC_ratio))+
  geom_rect(data = HS_events, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin,xmin = age_b1950_end, ymin = -Inf,ymax = Inf,
                fill = event_type), alpha = alpha_events,lty = 0)+
  geom_rect(data = LGM_event, inherit.aes = FALSE,
            aes(xmax = age_b1950_begin,xmin = age_b1950_end, ymin = -Inf,ymax = Inf,
                fill = event_type), alpha = alpha_events - 0.1,lty = 0 )+
  # ----------------- Box aesthetics ---
  scale_fill_manual(values = c(event_colors[2], "antiquewhite4"), name = "", guide = "none")+
  new_scale_fill()+
  new_scale_color()+
  annotate("segment", x = 21000, xend = 18200, y = 0.7, yend = 0.3947285, color = "#45A6BE",
           arrow = arrow(type = "closed", length = unit(0.035, "npc")), lwd = 0.9, alpha = 0.8, lineend = "round")+
  geom_crossbar(aes(xmin = age_end, xmax = age_begin, fill = source, color = source, lwd = source, alpha = source), width = 0.02,
                linejoin = "mitre", lineend = "square", middle.linetype = 0)+
  scale_x_continuous(limits = xlim_lgm_anom, n.breaks = xbreaks_lgm)+
  scale_y_continuous(limits = c(0,1), n.breaks = 6)+
  theme(legend.position = "bottom",
        plot.tag.position = c(0.09, 0.93))+
  scale_linewidth_manual(values = c(0.5, 0.5, 2), guide = "none")+
  scale_color_manual(values = c(col_itrace, oster_pal[["16ka-FWF"]], "#45A6BE"), name = "",
                     labels = c("iTraCE all forcings",
                                "Oster 2023 16ka-FWF",
                                "proxy-based reconstruction"))+
  scale_fill_manual(values = c(col_itrace, oster_pal[["16ka-FWF"]], "#45A6BE"), name = "",
                    labels = c("iTraCE all forcings",
                               "Oster 2023 16ka-FWF",
                               "proxy-based reconstruction"))+
  scale_alpha_manual(values = c(0.8, 0.8, 1), name = "",
                     labels = c("iTraCE all forcings",
                                "Oster 2023 16ka-FWF",
                                "proxy-based reconstruction"))+
  annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf,
           color = "black", size = f2_border_size_l)+
  labs(x = "Age (years BP)", y = "LS/LSC precipitation ratio")

### combine F5 panels ####

# LS panel height scaled to its y range relative to LSC panel
ls_limit_size <- 700+400
lsc_limt_size <- 600+1200
lsc_size_ref <- 0.4
ls_size <- lsc_size_ref*ls_limit_size/lsc_limt_size

f5 <- (f5_lsc + plot_spacer()+ f5_ls + f5_grad) +
  plot_layout(axes = "collect", ncol = 1, heights = c(lsc_size_ref, -0.023,
                                                      ls_size, 1-ls_size-lsc_size_ref))+
  plot_annotation(tag_levels = c("A", "B", "C", "D")) &
  theme(plot.tag = element_text(color = "black"))



ggsave(paste0(out_path, "Figure_5.png"),
       f5,
       width = fig_width_dc,
       height = fig_height_fullpage,
       units = "mm",
       dpi = fig_dpi)


## Figure 6: AR precipitation maps ####

### LGM: zonal (W) transport, landfall 36-38 N ####

f6_lgm <- ggplot() +
  geom_raster(data = lgm_df, aes(x = x, y = y, fill = p_mm), alpha = 0.92) +
  scale_fill_viridis_c(option = "mako", direction = -1,
                       limits = c(0, 60), oob = squish,
                       breaks = seq(0, 60, by = 10),
                       labels = c("0", "10", "20", "30", "40", "50", "≥60"),
                       name = "AR event-total precipitation (mm)",
                       na.value = "transparent",
                       guide = guide_colourbar(direction = "horizontal",
                                               title.position = "top", title.hjust = 0.5,
                                               barwidth = unit(5, "cm"),
                                               barheight = unit(0.4, "cm"))) +
  geom_contour(data = dem_df, aes(x = x, y = y, z = elev_m),
               breaks = seq(1500, 3500, by = 500),
               colour = "#666666", linewidth = 0.18, alpha = 0.55) +
  geom_sf(data = states, fill = NA, colour = "grey20", linewidth = 0.25) +
  annotate("rect", xmin = -125, xmax = -115, ymin = 36, ymax = 38,
           fill = "gold", alpha = 0.20, colour = "gold3",
           linetype = "dashed", linewidth = 0.3) +
  annotate("segment", x = -125.3, y = 37, xend = -123.5, yend = 37,
           colour = "white", linewidth = 1,
           arrow = arrow(length = unit(0.14, "cm"), type = "closed")) +
  annotate("segment", x = -125.3, y = 37, xend = -123.5, yend = 37,
           colour = "black", linewidth = 0.5,
           arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
  geom_point(data = sites, aes(x = lon, y = lat),
             colour = "black", fill = "white",
             shape = 21, size = 2.2, stroke = 0.9) +
  geom_label(data = sites,
             aes(x = lab_lon, y = lat, label = site_label, hjust = lab_hjust),
             size = 2.8, fontface = "bold", colour = "black",
             fill = "white", alpha = 0.7, linewidth = 0,
             label.padding = unit(0.08, "lines")) +
  coord_sf(xlim = c(-125, -115), ylim = c(33, 48.5), expand = FALSE) +
  labs(title = "Zonal moisture transport",
       subtitle = "landfall 36-38°N") +
  theme_map

### HS1: SSW (202.5 deg) transport, landfall 34-36 N ####

f6_hs1 <- ggplot() +
  geom_raster(data = hs1_df, aes(x = x, y = y, fill = p_mm), alpha = 0.92) +
  scale_fill_viridis_c(option = "mako", direction = -1,
                       limits = c(0, 60), oob = squish,
                       na.value = "transparent") +
  geom_contour(data = dem_df, aes(x = x, y = y, z = elev_m),
               breaks = seq(1500, 3500, by = 500),
               colour = "#666666", linewidth = 0.18, alpha = 0.55) +
  geom_sf(data = states, fill = NA, colour = "grey20", linewidth = 0.25) +
  annotate("rect", xmin = -125, xmax = -115, ymin = 34, ymax = 36,
           fill = "gold", alpha = 0.20, colour = "gold3",
           linetype = "dashed", linewidth = 0.3) +
  annotate("segment", x = -124.189, y = 33.337, xend = -123.5, yend = 35,
           colour = "white", linewidth = 1,
           arrow = arrow(length = unit(0.14, "cm"), type = "closed")) +
  annotate("segment", x = -124.189, y = 33.337, xend = -123.5, yend = 35,
           colour = "black", linewidth = 0.6,
           arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
  geom_point(data = sites, aes(x = lon, y = lat),
             colour = "black", fill = "white",
             shape = 21, size = 2.2, stroke = 0.9) +
  geom_label(data = sites,
             aes(x = lab_lon, y = lat, label = site_label, hjust = lab_hjust),
             size = 2.8, fontface = "bold", colour = "black",
             fill = "white", alpha = 0.7, linewidth = 0,
             label.padding = unit(0.08, "lines")) +
  coord_sf(xlim = c(-125, -115), ylim = c(33, 48.5), expand = FALSE) +
  labs(title = "More meridional moisture transport",
       subtitle = "landfall 34-36 °N") +
  theme_map +
  theme(legend.position = "none")

### anomaly: HS1 - LGM ####

f6_anom <- ggplot() +
  geom_raster(data = anom_df, aes(x = x, y = y, fill = anom_mm), alpha = 0.92) +
  scale_fill_stepsn(colours = anom_colors_14,
                    breaks = seq(-40, 40, length.out = 15),
                    labels = sprintf("%.0f", seq(-40, 40, length.out = 15)),
                    limits = c(-40, 40), oob = squish,
                    name = "AR precipitation anomaly (mm/event)",
                    na.value = "transparent",
                    guide = guide_colorsteps(direction = "horizontal",
                                             title.position = "top", title.hjust = 0.5,
                                             barwidth = unit(5, "cm"),
                                             barheight = unit(0.4, "cm"))) +
  geom_contour(data = dem_df, aes(x = x, y = y, z = elev_m),
               breaks = seq(1500, 3500, by = 500),
               colour = "#666666", linewidth = 0.18, alpha = 0.55) +
  geom_sf(data = states, fill = NA, colour = "grey20", linewidth = 0.25) +
  geom_point(data = sites, aes(x = lon, y = lat),
             colour = "black", fill = "white",
             shape = 21, size = 2.2, stroke = 0.9) +
  geom_label(data = sites,
             aes(x = lab_lon, y = lat, label = site_label, hjust = lab_hjust),
             size = 2.8, fontface = "bold", colour = "black",
             fill = "white", alpha = 0.7, linewidth = 0,
             label.padding = unit(0.08, "lines")) +
  coord_sf(xlim = c(-125, -115), ylim = c(33, 48.5), expand = FALSE) +
  labs(title = "Precipitation anomaly",
       subtitle = "A-B") +
  theme_map

### combine F6 panels ####

# legends stay attached to own panel (no guides = "collect")
f6 <- (f6_lgm | f6_hs1 | f6_anom) +
  plot_annotation(tag_levels = c("A", "B", "C"))

ggsave(paste0(out_path, "Figure_6.png"),
       f6,
       width = fig_width_dc,
       height = fig_height_fullpage*0.6,
       units = "mm",
       dpi = fig_dpi)




# SI FIGURES ####

## Figure S1: age model and growth rate ####

stal_labeller <- as_labeller(c("lsc2" = "LSC2", "lsc3" = "LSC3"))

fs1_top <- agedepth_cropped %>%
  mutate(type = "PSM") %>%
  ggplot(.)+
  geom_ribbon(data = copra_cropped, aes(x = Depth_mm, ymin = Age_25_Quantile, ymax = Age_975_Quantile,
                                        fill = type, color = type), alpha = 0.48, lty = 0)+
  geom_ribbon(aes(x = depth_mm, ymin = age_lci95, ymax = age_uci95,
                  fill = type, color = type), alpha = 0.28, lty = 0)+
  geom_line(data = copra_cropped, aes(x = Depth_mm, y = Age_yrBP, color = type), lwd = 1, lty = 6)+
  geom_line(aes(x = depth_mm, y = age_yrs, color = type), lwd = 1, lty = 6)+
  geom_errorbar(data = all_ages, aes(x = depth_mm,
                                     ymin = age_corr_yr_BP - age_corr_yr_BP_error,
                                     ymax = age_corr_yr_BP + age_corr_yr_BP_error),
                color = "black", width = 0, lwd = 0.5)+
  geom_point(data = all_ages, aes(x = depth_mm, y = age_corr_yr_BP),
             fill = "black", pch = 21, size = 1.3)+
  scale_color_manual(values = agemodel_color, name = "", guide = "none")+
  scale_fill_manual(values = agemodel_fill, name = "", guide = "none")+
  facet_wrap(.~stal_name, nrow = 1, labeller = stal_labeller, scales = "free_x")+
  theme(strip.background = element_rect(fill = "lightgrey"),
        panel.border = element_rect(fill = NA))+
  scale_y_continuous(n.breaks = 7, limits = xlim_t_full)+
  labs(x = "Depth from top (mm)", y = "Age (years BP)")

fs1_bottom <- ggplot()+
  geom_ribbon(data = psm_growth_rate, aes(x = depth_mm, ymin = mean - sd, ymax = mean + sd,
                                          fill = type, color = type), alpha = 0.28, lty = 0)+
  geom_line(data = copra_growth_rate, aes(x = depth_mid, y = R_mm_yr, color = type), lwd = 0.6)+
  geom_line(data = psm_growth_rate, aes(x = depth_mm, y = mean, color = type), lwd = 0.6)+
  scale_color_manual(values = agemodel_color, name = "")+
  scale_fill_manual(values = agemodel_fill, name = "", guide = "none")+
  facet_wrap(.~stal_name, nrow = 1, labeller = stal_labeller, scales = "free_x")+
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_blank(), panel.border = element_rect(fill = NA))+
  labs(x = "Depth from top (mm)", y = "Growth rate (mm/year)")

fs1_agemodel <- fs1_top / fs1_bottom +
  plot_layout(axes = "collect")


ggsave(paste0(out_path, "Figure_S1.png"),
       fs1_agemodel,
       width = fig_width_dc,
       height = fig_height_fullpage*0.7,
       units = "mm",
       dpi = fig_dpi)

## Figure S2: d44Ca vs age models ####

fs2_d44ca <- d44ca_age_models %>%
  ggplot(., aes(x = yrs_BP, y = d44Ca_BSE, color = stal_name))+
  geom_line(alpha = 1, lwd = 0.6)+
  geom_errorbar(aes(ymin = d44Ca_BSE - 0.07, ymax = d44Ca_BSE + 0.07), lwd = 0.4, alpha = 0.3)+
  geom_point(shape = 21, aes(fill = stal_name), size = f2_point_size/2, color = "black")+
  labs(x = "Age (years BP)", y = ca_ylab)+
  theme(legend.position = "bottom", panel.border = element_rect(fill = NA))+
  theme(strip.background = element_rect(fill = "lightgrey"),
        panel.border = element_rect(fill = NA))+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full/2)+
  scale_y_continuous(limits = c(-1.151, -0.37), breaks = c(-1, -0.8, -0.6, -0.4))+
  scale_color_manual(values = ca_colpal, name = "", labels = c("LSC2", "LSC3"))+
  scale_fill_manual(values = ca_colpal, name = "", labels = c("LSC2", "LSC3"))+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  facet_wrap(.~age_model, ncol = 2)


fs2_d44ca_by_stal <- d44ca_age_models %>%
  ggplot(., aes(x = yrs_BP, y = d44Ca_BSE, color = age_model))+
  geom_line(alpha = 1, lwd = 0.6)+
  geom_errorbar(aes(ymin = d44Ca_BSE - 0.07, ymax = d44Ca_BSE + 0.07), lwd = 0.4, alpha = 0.3)+
  geom_point(shape = 21, aes(fill = age_model), size = f2_point_size/2, color = "black", alpha = 0.8)+
  labs(x = "Age (years BP)", y = ca_ylab)+
  theme(legend.position = "bottom", panel.border = element_rect(fill = NA))+
  theme(strip.background = element_rect(fill = "lightgrey"),
        panel.border = element_rect(fill = NA))+
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full/2)+
  scale_y_continuous(limits = c(-1.151, -0.37), breaks = c(-1, -0.8, -0.6, -0.4))+
  scale_color_manual(values = agemodel_color, name = "")+
  scale_fill_manual(values = agemodel_color, name = "", guide = "none")+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  facet_wrap(.~stal_name, ncol = 2, labeller = stal_labeller)

fs2 <- fs2_d44ca_by_stal / fs2_d44ca +
  plot_layout(axes = "collect")


ggsave(paste0(out_path, "Figure_S2.png"),
       fs2,
       width = fig_width_dc,
       height = fig_height_fullpage*0.7,
       units = "mm",
       dpi = fig_dpi)


## Figure S3: f vs TAP, prior and posterior ####

fs3_colors <- c(prior = "grey50", lsc2 = fpal[1], lsc3 = fpal[2])
fs3_fills  <- c(prior = "grey70", lsc2 = fpal[1], lsc3 = fpal[2])
fs3_labels <- c(prior = "prior", lsc2 = "LSC2 posterior", lsc3 = "LSC3 posterior")

# prior drawn first, underneath posteriors
fs3 <- ggplot()+
  geom_ribbon(data = filter(f_TAP_curves, source == "prior"),
              aes(x = TAP_mm_yr, ymin = lci, ymax = uci, fill = source),
              alpha = 0.3, color = NA)+
  geom_line(data = filter(f_TAP_curves, source == "prior"),
            aes(x = TAP_mm_yr, y = median, color = source),
            lwd = 0.7)+
  geom_ribbon(data = filter(f_TAP_curves, source != "prior"),
              aes(x = TAP_mm_yr, ymin = lci, ymax = uci, fill = source),
              alpha = 0.3, color = NA)+
  geom_line(data = filter(f_TAP_curves, source != "prior"),
            aes(x = TAP_mm_yr, y = median, color = source),
            lwd = 0.7, alpha = 0.8)+
  scale_color_manual(values = fs3_colors, labels = fs3_labels, name = "")+
  scale_fill_manual(values = fs3_fills,  labels = fs3_labels, name = "")+
  labs(x = "Annual precipitation (mm/year)", y = f_lab)+
  coord_cartesian(ylim = c(0, 1))+
  scale_x_continuous(limits = c(0, 2500),
                     expand = expansion(mult = c(0.01, 0.03)))+
  theme(legend.position = c(0.82, 0.22),
        legend.background = element_rect(fill = alpha("white", 0.6), color = NA),
        legend.key.size = unit(3, "mm"),
        axis.line = element_line())


ggsave(paste0(out_path, "Figure_S3.png"),
       fs3,
       width = fig_width_ohc,
       height = fig_height_thirdpage,
       units = "mm",
       dpi = fig_dpi)




## Figure S6: Rayleigh-only unrealistic f ####

fs6_labels <- data.frame(stal_name = c("LSC2", "LSC2",
                                       "LSC3", "LSC3"),
                         d44Ca_init = c(mean_hostrock, min_hostrock,
                                        mean_hostrock, min_hostrock),
                         x = c(27800, 27800,
                               36300, 36300),
                         y = c(0.714, 0.592,
                               0.829, 0.687))

fs6 <- frayleigh %>%
  left_join(., fs6_labels, by = c("stal_name", "d44Ca_init")) %>%
  ggplot(., aes(x = age_yrs_copra, y = f_rayleigh, alpha = as.factor(d44Ca_init),
                color = stal_name))+
  geom_hline(yintercept = 1, color = "#DB373A", lty = 2, lwd = 0.5)+
  geom_line(aes(group = alpha_hostrock_variant), lwd = 0.9)+
  scale_alpha_manual(values = c(1, 0.4), guide = "none")+
  scale_color_manual(values = ca_init_pal, guide = "none")+
  geom_text(aes(x = x, y = y, label = paste0(d44ca_init_tag, ": ", as.character(d44Ca_init))),
            hjust = 0, parse = TRUE, size = 2.5)+
  ylab(f_lab)+
  xlab("Age (years BP)")+
  facet_wrap(.~stal_name, ncol = 1)+
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)+
  scale_x_continuous(limits = c(xlim_t_full[1], 38500), n.breaks = xbreaks_t_full)+
  annotate("segment", x = -Inf, xend = -Inf, y = Inf, yend = Inf,
           color = "black", size = f2_border_size_l)+
  theme_bw()


ggsave(paste0(out_path, "Figure_S6.png"),
       fs6,
       width = fig_width_dc,
       height = fig_height_halfpage,
       units = "mm",
       dpi = fig_dpi)


## Figure S7: d13C PCP corrections for A = -5, -8, -11 ####

# color by stalagmite (Fig 2 / Fig 4 d13C palette); linewidth + alpha encode the
# correction series: raw darkest, A = -5 / -8 / -11 progressively lighter / thinner
s7_alpha <- c("stalagmite" = 1, "no PCP, A = -5" = 0.9,
              "no PCP, A = -8" = 0.65, "no PCP, A = -11" = 0.4)
s7_lwd   <- c("stalagmite" = 0.95, "no PCP, A = -5" = 0.65,
              "no PCP, A = -8" = 0.55, "no PCP, A = -11" = 0.45)

fs7 <- ggplot(s7_long, aes(x = age_yrs, y = d13C,
                           color = stal_label,
                           alpha = series,
                           linewidth = series,
                           group = interaction(stal_label, series))) +
  geom_line() +
  facet_wrap(~ stal_label, ncol = 1) +
  scale_color_manual(values = c("LSC2" = proxypal[12], "LSC3" = proxypal[8]),
                     name = "", guide = "none") +
  scale_alpha_manual(values = s7_alpha, name = "") +
  scale_linewidth_manual(values = s7_lwd, name = "") +
  scale_x_continuous(limits = xlim_t_full, n.breaks = xbreaks_t_full) +
  labs(x = "Age (years BP)", y = clab) +
  theme(strip.background = element_rect(fill = "grey92"),
        panel.border = element_rect(fill = NA, color = "black",
                                    size = f2_border_size_l),
        panel.grid.minor = element_blank(),
        legend.position = "bottom") +
  guides(alpha = guide_legend(nrow = 1, override.aes = list(color = proxypal[8])),
         linewidth = guide_legend(nrow = 1, override.aes = list(color = proxypal[8])))


ggsave(paste0(out_path, "Figure_S7.png"),
       fs7,
       width = fig_width_dc,
       height = 140,
       units = "mm",
       dpi = fig_dpi)


## Figure S8: T-forcing sensitivity (LSC3) ####

# A (left): main run (iTraCE + CRACLE) vs CRACLE-only, 14-22 ka
# B (right): main run vs cave T fixed at Pleistocene mean (6.35 °C), full record
# main run in Fig 3 colours; alternative run on top

s8_lw    <- setNames(c(0.9, 0.75), s8_run_levels)
s8_alpha <- setNames(c(1, 0.65), s8_run_levels)
s8_lw_ft    <- setNames(c(0.9, 0.75), s8_run_levels_ft)
s8_alpha_ft <- setNames(c(1, 0.65), s8_run_levels_ft)
s8_ribbon_alpha <- 0.6

s8_guide <- guide_legend(override.aes = list(color = c("grey15", s8_alt_col),
                                             alpha = c(1, 1)))

### A: iTraCE+CRACLE vs CRACLE-only ####

fs8_a_forcing <- ggplot(mapping = aes(x = age_yrs, y = mat_c)) +
  geom_vline(aes(xintercept = 20000), color = tpal[["iTraCE"]], lty = 5, lwd = 0.6, alpha = 0.8)+
  geom_ribbon(data = cracle_binned_used,
              aes(ymin = mat_c - stdev, ymax = mat_c + stdev),
              fill = tpal[["CRACLE"]], alpha = 0.18, color = NA) +
  geom_ribbon(data = cracle_binned_unused,
              aes(ymin = mat_c - stdev, ymax = mat_c + stdev),
              fill = NA, color = s8_alt_col, lty = 2) +
  geom_line(data = itr_temp, color = tpal[["iTraCE"]], lwd = 0.9, alpha = 1) +
  geom_line(data = cracle_binned_used, color = tpal[["CRACLE"]], lwd = 0.9, alpha = 1) +
  geom_line(data = cracle_binned_unused, color = s8_alt_col, lwd = 0.75, alpha = 0.65) +
  labs(x = "Age (years)", y = mat_lab, tag = "A") +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line()) +
  theme(legend.position = "") +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(limits = c(t_ymin, t_ymax),
                     breaks = seq(2, 10, 2),
                     expand = expansion(mult = c(0.01, 0.01)),
                     sec.axis = sec_axis(~ . - cracle_offset,
                                         name = expression("CRACLE anomaly ("*degree*"C)"),
                                         breaks = seq(-6, 2, 2))) +
  annotate("text", x = 15000, y = t_ymax - 1, label = "iTraCE",fontface = "bold",
           hjust = 0, vjust = 0.5, size = 3, color = tpal[["iTraCE"]]) +
  annotate("text", x = 20500, y = 8, label = "CRACLE", fontface = "bold",
           hjust = 0, vjust = 0.5, size = 3, color = tpal[["CRACLE"]]) +
  annotate("text", x = 14000, y = 4, label = "CRACLE", fontface = "bold",
           hjust = 0, vjust = 0, size = 3, color = s8_alt_col) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r) +
  annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf,
           color = "black", size = f2_border_size_l)

fs8_a_tcave <- ggplot(s8_tcave, aes(x = age_yrs, y = mean)) +
  geom_ribbon(data = filter(s8_tcave, run == s8_run_levels[1]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = tpal[["CRACLE"]], alpha = 0.18, color = NA) +
  geom_ribbon(data = filter(s8_tcave, run == s8_run_levels[2]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = NA,  color = s8_alt_col, lty = 2) +
  geom_line(aes(color = run, linewidth = run, alpha = run)) +
  scale_color_manual(values = setNames(c(tpal[["iTraCE"]], s8_alt_col), s8_run_levels), guide = "none") +
  scale_linewidth_manual(values = s8_lw, name = "", guide = s8_guide) +
  scale_alpha_manual(values = s8_alpha, guide = "none") +
  labs(x = "Age (years)", y = tcave_lab) +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(limits = c(4,10), breaks = seq(6,10,2)) +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line()) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

fs8_a_f <- ggplot(s8_f, aes(x = age_yrs, y = mean)) +
  geom_ribbon(data = filter(s8_f, run == s8_run_levels[1]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = fpal[2], alpha = s8_ribbon_alpha, color = NA) +
  geom_ribbon(data = filter(s8_f, run == s8_run_levels[2]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = NA, color = s8_alt_col, lty = 2) +
  geom_line(aes(color = run, linewidth = run, alpha = run)) +
  scale_color_manual(values = setNames(c(fpal[2], s8_alt_col), s8_run_levels), guide = "none") +
  scale_linewidth_manual(values = s8_lw, name = "", guide = s8_guide) +
  scale_alpha_manual(values = s8_alpha, guide = "none") +
  labs(x = "Age (years)", y = f_lab) +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(n.breaks = 6) +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line()) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

fs8_a_init <- ggplot(s8_init, aes(x = age_yrs, y = mean)) +
  geom_hline(yintercept = init_refs$ref_mean, lty = 4, lwd = 0.6, color = ca_init_pal[2]) +
  geom_hline(yintercept = c(init_refs$ref_min, init_refs$ref_max), lty = 2, lwd = 0.5, color = ca_init_pal[2]) +
  geom_ribbon(data = filter(s8_init, run == s8_run_levels[1]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = ca_init_pal[2], alpha = s8_ribbon_alpha, color = NA) +
  geom_ribbon(data = filter(s8_init, run == s8_run_levels[2]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = NA, color = s8_alt_col, lty = 2) +
  geom_line(aes(color = run, linewidth = run, alpha = run)) +
  scale_color_manual(values = setNames(c(ca_init_pal[2], s8_alt_col), s8_run_levels), guide = "none") +
  scale_linewidth_manual(values = s8_lw, name = "", guide = s8_guide) +
  scale_alpha_manual(values = s8_alpha, guide = "none") +
  labs(x = "Age (years)", y = d44ca_init_lab) +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(position = "left", limits = c(-0.29, -0.55), breaks = seq(-0.5, -0.3, 0.05)) +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line()) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

fs8_a_e <- ggplot(s8_e, aes(x = age_yrs, y = mean)) +
  geom_hline(yintercept = e_refs$ref_mean, lty = 4, lwd = 0.6, color = Dcorr_pal[2]) +
  geom_hline(yintercept = c(e_refs$ref_min, e_refs$ref_max), lty = 2, lwd = 0.5, color = Dcorr_pal[2]) +
  geom_ribbon(data = filter(s8_e, run == s8_run_levels[1]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = Dcorr_pal[2], alpha = s8_ribbon_alpha, color = NA) +
  geom_ribbon(data = filter(s8_e, run == s8_run_levels[2]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = NA, color = s8_alt_col, lty = 2) +
  geom_line(aes(color = run, alpha = run), lwd = 0.9) +
  scale_color_manual(values = setNames(c(Dcorr_pal[2], s8_alt_col), s8_run_levels), guide = "none") +
  scale_alpha_manual(values = s8_alpha, guide = "none") +
  labs(x = "Age (years)", y = e_corr_lab) +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(position = "left") +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.line.x = element_line(),
        axis.ticks.y = element_line()) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r) +
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf,
           color = "black", size = f2_border_size_l)

### B: iTraCE+CRACLE vs fixed T ####

fs8_b_forcing <- ggplot(mapping = aes(x = age_yrs, y = mat_c)) +
  geom_ribbon(data = cracle_binned_used,
              aes(ymin = mat_c - stdev, ymax = mat_c + stdev),
              fill = tpal[["CRACLE"]], alpha = 0.18, color = NA) +
  geom_line(data = itr_temp, color = tpal[["iTraCE"]], lwd = 0.9, alpha = 1) +
  geom_line(data = cracle_binned_used, color = tpal[["CRACLE"]], lwd = 0.9, alpha = 1) +
  labs(x = "Age (years)", y = mat_lab, tag = "B") +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line()) +
  theme(legend.position = "") +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(limits = c(t_ymin, t_ymax),
                     breaks = seq(2, 10, 2),
                     expand = expansion(mult = c(0.01, 0.01)),
                     sec.axis = sec_axis(~ . - cracle_offset,
                                         name = expression("CRACLE anomaly ("*degree*"C)"),
                                         breaks = seq(-6, 2, 2))) +
  annotate("segment", x = 14000, xend = 36100, y = t_fixed_pleistmean, yend = t_fixed_pleistmean,
           color = s8_alt_col, alpha = 0.65, lwd = 0.75)+
  annotate("text", x = 15000, y = t_ymax - 1, label = "iTraCE",fontface = "bold",
           hjust = 0, vjust = 0.5, size = 3, color = tpal[["iTraCE"]]) +
  annotate("text", x = 20500, y = 8, label = "CRACLE", fontface = "bold",
           hjust = 0, vjust = 0.5, size = 3, color = tpal[["CRACLE"]]) +
  annotate("text", x = 14000, y = t_fixed_pleistmean - 0.3, label = "Fixed T", fontface = "bold",
           hjust = 0, vjust = 1, size = 3, color = s8_alt_col) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r) +
  annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf,
           color = "black", size = f2_border_size_l)

fs8_b_tcave <- ggplot(s8_tcave_ft, aes(x = age_yrs, y = mean)) +
  geom_ribbon(data = filter(s8_tcave_ft, run == s8_run_levels_ft[1]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = tpal[["CRACLE"]], alpha = 0.18, color = NA) +
  geom_line(aes(color = run, linewidth = run, alpha = run)) +
  scale_color_manual(values = setNames(c(tpal[["iTraCE"]], s8_alt_col), s8_run_levels_ft), guide = "none") +
  scale_linewidth_manual(values = s8_lw_ft, name = "", guide = s8_guide) +
  scale_alpha_manual(values = s8_alpha_ft, guide = "none") +
  labs(x = "Age (years)", y = tcave_lab) +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(position = "right", limits = c(4,10), breaks = seq(6,10,2)) +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line()) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

fs8_b_f <- ggplot(s8_f_ft, aes(x = age_yrs, y = mean)) +
  geom_ribbon(data = filter(s8_f_ft, run == s8_run_levels_ft[1]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = fpal[2], alpha = s8_ribbon_alpha, color = NA) +
  geom_ribbon(data = filter(s8_f_ft, run == s8_run_levels_ft[2]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = NA, color = s8_alt_col, lty = 2) +
  geom_line(aes(color = run, linewidth = run, alpha = run)) +
  scale_color_manual(values = setNames(c(fpal[2], s8_alt_col), s8_run_levels_ft), guide = "none") +
  scale_linewidth_manual(values = s8_lw_ft, name = "", guide = s8_guide) +
  scale_alpha_manual(values = s8_alpha_ft, guide = "none") +
  labs(x = "Age (years)", y = f_lab) +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(n.breaks = 6, position = "right") +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line()) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

fs8_b_init <- ggplot(s8_init_ft, aes(x = age_yrs, y = mean)) +
  geom_hline(yintercept = init_refs$ref_mean, lty = 4, lwd = 0.6, color = ca_init_pal[2]) +
  geom_hline(yintercept = c(init_refs$ref_min, init_refs$ref_max), lty = 2, lwd = 0.5, color = ca_init_pal[2]) +
  geom_ribbon(data = filter(s8_init_ft, run == s8_run_levels_ft[1]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = ca_init_pal[2], alpha = s8_ribbon_alpha, color = NA) +
  geom_ribbon(data = filter(s8_init_ft, run == s8_run_levels_ft[2]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = NA, color = s8_alt_col, lty = 2) +
  geom_line(aes(color = run, linewidth = run, alpha = run)) +
  scale_color_manual(values = setNames(c(ca_init_pal[2], s8_alt_col), s8_run_levels_ft), guide = "none") +
  scale_linewidth_manual(values = s8_lw_ft, name = "", guide = s8_guide) +
  scale_alpha_manual(values = s8_alpha_ft, guide = "none") +
  labs(x = "Age (years)", y = d44ca_init_lab) +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(position = "right", limits = c(-0.29, -0.55), breaks = seq(-0.5, -0.3, 0.05)) +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line()) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r)

fs8_b_e <- ggplot(s8_e_ft, aes(x = age_yrs, y = mean)) +
  geom_hline(yintercept = e_refs$ref_mean, lty = 4, lwd = 0.6, color = Dcorr_pal[2]) +
  geom_hline(yintercept = c(e_refs$ref_min, e_refs$ref_max), lty = 2, lwd = 0.5, color = Dcorr_pal[2]) +
  geom_ribbon(data = filter(s8_e_ft, run == s8_run_levels_ft[1]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = Dcorr_pal[2], alpha = s8_ribbon_alpha, color = NA) +
  geom_ribbon(data = filter(s8_e_ft, run == s8_run_levels_ft[2]), aes(ymin = mean - sd, ymax = mean + sd),
              fill = NA, color = s8_alt_col, lty = 2) +
  geom_line(aes(color = run, linewidth = run, alpha = run)) +
  scale_color_manual(values = setNames(c(Dcorr_pal[2], s8_alt_col), s8_run_levels_ft), guide = "none") +
  scale_linewidth_manual(values = s8_lw_ft, name = "", guide = s8_guide) +
  scale_alpha_manual(values = s8_alpha_ft, guide = "none") +
  labs(x = "Age (years)", y = e_corr_lab) +
  scale_x_continuous(limits = s8_xlim, n.breaks = xbreaks_t_full) +
  scale_y_continuous(position = "right") +
  theme(legend.position = "bottom",
        axis.line.y = element_blank(),
        axis.line.x = element_line(),
        axis.ticks.y = element_line()) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_l) +
  annotate("segment", x = Inf, xend = Inf, y = -Inf, yend = Inf,
           color = "black", size = f2_border_size_r) +
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf,
           color = "black", size = f2_border_size_l)

### combine S8 panels ####

# flat 5x2 grid; legend.position via plot_annotation
s8_spheight <- -0.2

fs8 <- wrap_plots(
  fs8_a_forcing + coord_cartesian(xlim = s8_zoom_x), fs8_b_forcing,
  plot_spacer(), plot_spacer(),
  fs8_a_tcave   + coord_cartesian(xlim = s8_zoom_x), fs8_b_tcave,
  plot_spacer(), plot_spacer(),
  fs8_a_f       + coord_cartesian(xlim = s8_zoom_x), fs8_b_f,
  plot_spacer(), plot_spacer(),
  fs8_a_init    + coord_cartesian(xlim = s8_zoom_x), fs8_b_init,
  plot_spacer(), plot_spacer(),
  fs8_a_e       + coord_cartesian(xlim = s8_zoom_x), fs8_b_e,
  ncol = 2, byrow = TRUE, widths = c(0.4, 0.6),
  heights = c(1, s8_spheight,
              1, s8_spheight,
              1, s8_spheight,
              1, s8_spheight,
              1),
  guides = "collect", axes = "keep", axis_titles = "collect_y"
) +
  plot_annotation(theme = theme(legend.position = ""))


ggsave(paste0(out_path, "Figure_S8.png"),
       fs8,
       width = fig_width_dc*1.3,
       height = 235,
       units = "mm",
       dpi = fig_dpi)
