# US-Kon thermal-response demo

This demo reproduces the site-level thermal response and future nighttime ecosystem respiration (ER) calculations for US-Kon using surface soil temperature (TS). It uses the same FLUXNET Shuttle source as the main analysis. Run the commands below from the project root. The demo includes a snapshot of the shared helpers and the study tables used for D03 and D04.

## Setup

Install the R packages used by the scripts and configure [CmdStan through cmdstanr](https://mc-stan.org/cmdstanr/articles/cmdstanr.html).

``` r
install.packages(c("brms", "car", "caret", "data.table", "dplyr", "ggplot2",
                   "gslnls", "lubridate", "mgcv", "nlme", "randomForest",
                   "rsample", "tibble", "tidyr", "zoo"))
```

## Run with the prepared inputs

The folder includes `US-Kon_ac.csv`, `US-Kon_nightNEE.csv`, and `growing_season_feature_Shuttle_1site.csv`. Start with D02a and run each script in a separate R session.

``` sh
Rscript Demo_code_data_for_1site/D02a_estimate_total_TAS_use_moving_window.R
Rscript Demo_code_data_for_1site/D02b_estimate_direct_TAS_use_moving_window.R
Rscript Demo_code_data_for_1site/D03_identify_thermal_response_driver.R
Rscript Demo_code_data_for_1site/D04_thermal_response_effect_on_future_ecosystem_respiration.R
```

| Script | Inputs and outputs |
|------------------------------------|------------------------------------|
| **D02a** | Uses the prepared meteorology and nighttime NEE to select a control year and estimate total TAS. Writes `TS_outcome_temp_1site.csv` and `TS_outcome_siteyear_temp_1site.csv`. |
| **D02b** | Uses the prepared files and bundled ERA5-Land soil moisture to estimate direct TAS, accounting for soil moisture and the daytime NEE productivity proxy. Writes `TS_outcome_temp_water_gpp_1site.csv` and `TS_outcome_siteyear_temp_water_gpp_1site.csv`. |
| **D03** | Fits driver models across sites using the bundled `TS_acclimation_data.csv`. Uses the full study table because a single site cannot identify cross-site drivers. Writes `TS_varImp_plot.csv` and `TS_partial_plot.csv`. |
| **D04** | Uses the prepared files, D02a’s control year and total TAS, and the bundled monthly warming input. Fits reference-year curves within windows and applies the climate–vegetation GPP and long-term RECO adjustments using the bundled `GPP_change_ssp245_climate_IGBP.csv` and `TS_outcome_siteperiod_longterm.csv`. Writes `TS_acclimation_data_future_ssp245_1site.csv`. |

The scripts write results in the demo folder and replace earlier outputs with the same names. D02a, D02b, and D04 fit Bayesian models, so runtime depends on the machine and results can vary slightly.

## Optional D01 preprocessing

Obtain the half-hourly US-Kon FLUXNET Shuttle file `AMF_US-Kon_FLUXNET_FLUXMET_HH_2004-2019_v1.3_r1.csv` and keep it outside the repository because of its large file size (approximately 400 MB).

Open `D01_filter_high_quality_night_respiration_FluxShuttle.R` and edit `raw_csv` to point to your local raw data file. For example:

``` r
raw_csv <- file.path("/path/to/raw/data",
                     "AMF_US-Kon_FLUXNET_FLUXMET_HH_2004-2019_v1.3_r1.csv")
```

Run D01 from the project root before D02a to regenerate the three prepared files.

``` sh
Rscript Demo_code_data_for_1site/D01_filter_high_quality_night_respiration_FluxShuttle.R
```
