# LSC calcium isotope proxy system model

Code and data to reproduce the Bayesian proxy system model (PSM) results and the manuscript figures for stalagmites LSC2 and LSC3 from Lake Shasta Caverns, California.

The PSM (JAGS) models stalagmite d44Ca as a function of prior calcite precipitation (f), driven by total annual precipitation (TAP), growth rate, cave temperature and the d44Ca of the initial solution. It runs on independent depth grids for the two stalagmites and a shared 150-year time grid for TAP and cave temperature.

## Structure

<pre><code>
code_repo.Rproj
input_data/                 input data
code/
  psm/                      JAGS model and runner
  data_processing/          posterior summaries
  pcp_removal/              PCP correction of d18O and d13C
output_primary/             posterior summaries and PCP-corrected d18O/d13C
  psm_runs/                 folder for run metadata; jagsUI output<sup>1</sup> 
plotting/                   figure scripts
  figures/                  figures
</code></pre>
<sup>1</sup> large PSM output files can be accessed on [Zenodo](https://bit.ly/4khP5ju). 

## Workflow

1. `code/psm/run_psm.R` runs the PSM and writes `output_primary/psm_runs/psm_<t_forcing>_jags_out.rds` and `psm_<t_forcing>_metadata.rds`. `t_forcing` sets the cave temperature forcing:
   - `"itrace_cracle"`: iTraCE + CRACLE spliced MAT (main run)
   - `"cracle"`: CRACLE MAT only (Fig. S8, sensitivity test)
   - `"fixed"`: cave temperature fixed at 6.35 °C (Fig. S8; `lsc_jags_model_fixedT.R`, sensitivity test)
2. `code/data_processing/export_posteriors.R` writes the posterior summaries `output_primary/psm_<t_forcing>_*.csv`.
3. `code/pcp_removal/pcp_corrections.R` writes `output_primary/pcp_corrected_C_O_isotopes.csv`.
4. `plotting/make_ms_figures.R` writes Figures 2–6, S1–S3 and S6–S8 to `plotting/figures/`. 

## Output files

| File | Content |
|---|---|
| `psm_<t_forcing>_TAP_post.csv` | TAP (mm/yr) on the time grid |
| `psm_<t_forcing>_T_cave_post.csv` | cave temperature (°C) on the time grid |
| `psm_<t_forcing>_age_depth_post.csv` | age-depth models |
| `psm_<t_forcing>_stalgrid_post.csv` | `nu` (growth rate, mm/yr), `f` and `d44Ca_init` on the depth grids; `eps_corr`, `log_nu` and `d44Ca_stal` at the d44Ca sample depths |
| `psm_<t_forcing>_f_TAP_scalars_post.csv` | posterior draws of the f(TAP) parameters (every 100th draw) |
| `pcp_corrected_C_O_isotopes.csv` | d18O and d13C corrected for PCP |

Summaries give posterior mean, median, SD and 95% credible interval (`lci95`, `uci95`). Ages are in years BP (1950).

## Input data

| File | Content |
|---|---|
| `LSC_U_Th_dates.csv` | U/Th dates |
| `LSC2_d44Ca_data.csv`, `LSC3_d44Ca_data.csv` | d44Ca |
| `LSC2_d13C_d18O_data.csv`, `LSC3_d13C_d18O_data.csv` | d13C and d18O |
| `LSC2_copra_ageModel.csv`, `LSC3_copra_ageModel.csv` | COPRA age models |
| `Shasta_iTraCE_plus_CRACLE_spliced.csv` | iTraCE MAT (He et al., 2021) at the LSC grid cell spliced with CRACLE MAT (> 20 ka) (Harbert & Nixon, 2018) |
| `CRACLE_MAT_condi_origk.csv` | CRACLE MAT anomaly (Harbert & Nixon, 2018) |
| `itrace_lsc_surprise_origdecadal_centennial.csv` | iTraCE precipitation (all forcings), centennial means, LSC and Lake Surprise (He et al., 2021) |
| `itrace_lsc_surprise_precc_precl_centennial.csv` | iTraCE precipitation (ice sheets, greenhouse gases, orbital; no meltwater), centennial means (He et al., 2021) |
| `Lake_surprise_new_clumped_precip_reconstruction.csv` | Lake Surprise clumped isotope precipitation reconstruction (Santi et al., 2020) |
| `sio_r1_composite_W_36-38.tif`, `sio_r1_composite_SSW_34-36.tif` | mean AR event-total precipitation (mm), SIO-R1 catalog (Gershunov et al., 2017), by landfall band and IVT direction |
| `wna_dem_z5.tif` | digital elevation model, western North America: AWS Terrain Tiles, zoom 5 (GMTED2010, Danielson & Gesch, 2011; ETOPO1 bathymetry, Amante & Eakins, 2009), downloaded with elevatr 0.99.0 (Hollister et al., 2023) |
| `site_coordinates.csv` | site coordinates |
| `Rasmussen2014_DO_event_chronology.csv` | Greenland stadial/interstadial chronology (Rasmussen et al., 2014) |
| `GICC05_NGRIP_20y_10sep2007.csv` | NGRIP d18O, 20-year means on the GICC05 chronology (Rasmussen et al., 2006; Andersen et al., 2006; Svensson et al., 2006), from https://www.iceandclimate.nbi.ku.dk/data/ |
| `Springer2015_TableS2_Mojave_GW.csv` | Mojave groundwater discharge ages (Springer et al., 2015) |

## Software

PSM: R 4.3.1, JAGS 4.3.1, jagsUI 1.6.2, tidyverse 2.0.0.

Posterior summaries, PCP correction and figures: R 4.5.2 with tidyverse 2.0.0, imputeTS 3.4, patchwork 1.3.2, ggnewscale 0.5.2, ggrepel 0.9.7, scales 1.4.0, terra 1.8.93, sf 1.1.0, rnaturalearth 1.2.0 and rnaturalearthhires 1.0.0.9000.

## References

Amante, C., & Eakins, B. W. (2009). ETOPO1 1 arc-minute global relief model: Procedures, data sources and analysis. NOAA Technical Memorandum NESDIS NGDC-24. National Geophysical Data Center, NOAA. https://doi.org/10.7289/V5C8276M

Andersen, K. K., Svensson, A., Johnsen, S. J., Rasmussen, S. O., Bigler, M., Röthlisberger, R., Ruth, U., Siggaard-Andersen, M.-L., Steffensen, J. P., Dahl-Jensen, D., Vinther, B. M., & Clausen, H. B. (2006). The Greenland Ice Core Chronology 2005, 15-42 ka. Part 1: Constructing the time scale. Quaternary Science Reviews, 25(23-24), 3246-3257. https://doi.org/10.1016/j.quascirev.2006.08.002

Danielson, J. J., & Gesch, D. B. (2011). Global multi-resolution terrain elevation data 2010 (GMTED2010). U.S. Geological Survey Open-File Report 2011-1073. https://doi.org/10.3133/ofr20111073

Gershunov, A., Shulgina, T., Ralph, F. M., Lavers, D. A., & Rutz, J. J. (2017). Assessing the climate-scale variability of atmospheric rivers affecting western North America. Geophysical Research Letters, 44(15), 7900-7908. https://doi.org/10.1002/2017GL074175

Harbert, R. S., & Nixon, K. C. (2018). Quantitative Late Quaternary climate reconstruction from plant macrofossil communities in western North America. Open Quaternary, 4, 8. https://doi.org/10.5334/oq.46

He, C., Liu, Z., Otto-Bliesner, B. L., Brady, E. C., Zhu, C., Tomas, R., Clark, P. U., Zhu, J., Jahn, A., Gu, S., Zhang, J., Nusbaumer, J., Noone, D., Cheng, H., Wang, Y., Yan, M., & Bao, Y. (2021). Hydroclimate footprint of pan-Asian monsoon water isotope during the last deglaciation. Science Advances, 7(4), eabe2611. https://doi.org/10.1126/sciadv.abe2611

Hollister, J., Shah, T., Nowosad, J., Robitaille, A., Beck, M., & Johnson, M. (2023). elevatr: Access elevation data from various APIs (R package version 0.99.0). https://doi.org/10.5281/zenodo.8335450

Rasmussen, S. O., Andersen, K. K., Svensson, A. M., Steffensen, J. P., Vinther, B. M., Clausen, H. B., Siggaard-Andersen, M.-L., Johnsen, S. J., Larsen, L. B., Dahl-Jensen, D., Bigler, M., Röthlisberger, R., Fischer, H., Goto-Azuma, K., Hansson, M. E., & Ruth, U. (2006). A new Greenland ice core chronology for the last glacial termination. Journal of Geophysical Research: Atmospheres, 111, D06102. https://doi.org/10.1029/2005JD006079

Rasmussen, S. O., Bigler, M., Blockley, S. P., Blunier, T., Buchardt, S. L., Clausen, H. B., Cvijanovic, I., Dahl-Jensen, D., Johnsen, S. J., Fischer, H., Gkinis, V., Guillevic, M., Hoek, W. Z., Lowe, J. J., Pedro, J. B., Popp, T., Seierstad, I. K., Steffensen, J. P., Svensson, A. M., ... Winstrup, M. (2014). A stratigraphic framework for abrupt climatic changes during the Last Glacial period based on three synchronized Greenland ice-core records: Refining and extending the INTIMATE event stratigraphy. Quaternary Science Reviews, 106, 14-28. https://doi.org/10.1016/j.quascirev.2014.09.007

Santi, L. M., Arnold, A. J., Ibarra, D. E., Whicker, C. A., Mering, J. A., Lomarda, R. B., Lora, J. M., & Tripati, A. (2020). Clumped isotope constraints on changes in latest Pleistocene hydroclimate in the northwestern Great Basin: Lake Surprise, California. GSA Bulletin, 132(11-12), 2669-2683. https://doi.org/10.1130/B35484.1

Springer, K. B., Manker, C. R., & Pigati, J. S. (2015). Dynamic response of desert wetlands to abrupt climate change. Proceedings of the National Academy of Sciences, 112(47), 14522-14526. https://doi.org/10.1073/pnas.1513352112

Svensson, A., Andersen, K. K., Bigler, M., Clausen, H. B., Dahl-Jensen, D., Davies, S. M., Johnsen, S. J., Muscheler, R., Rasmussen, S. O., Röthlisberger, R., Steffensen, J. P., & Vinther, B. M. (2006). The Greenland Ice Core Chronology 2005, 15-42 ka. Part 2: Comparison to other records. Quaternary Science Reviews, 25(23-24), 3258-3267. https://doi.org/10.1016/j.quascirev.2006.08.003

## License

Shield: [![CC BY-SA 4.0][cc-by-sa-shield]][cc-by-sa]

This work is licensed under a
[Creative Commons Attribution-ShareAlike 4.0 International License][cc-by-sa].

[![CC BY-SA 4.0][cc-by-sa-image]][cc-by-sa]

[cc-by-sa]: http://creativecommons.org/licenses/by-sa/4.0/
[cc-by-sa-image]: https://licensebuttons.net/l/by-sa/4.0/88x31.png
[cc-by-sa-shield]: https://img.shields.io/badge/License-CC%20BY--SA%204.0-lightgrey.svg
