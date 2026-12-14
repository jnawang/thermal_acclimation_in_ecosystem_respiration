# Strength and drivers of thermal responses in ecosystem respiration

## Project objectives:

**1.** Develop algorithms to estimate site-specific total and direct thermal response strength in ecosystem respiration (ER) using global eddy-covariance data.

**2.** Estimate total and direct thermal response strength at 222 terrestrial ecosystems.

**3.** Identify drivers of total and direct thermal response strength.

**4.** Predict how thermal responses will influence future warming-induced change in ER.

## Structure of R Scripts in *workflows*:
0.  Major functions for this project
-   `00_functions.R`:
    This file contains shared R functions for preparing site data, estimating soil temperature, and selecting reference years for ecosystem respiration analyses.

    | Function | What it does |
    |---|---|
    | `reconstruct_missing_TS()` | Estimates soil temperature using data from other sites when the target site has no soil temperature measurements. |
    | `reconstruct_TS()` | Reconstructs a site's soil temperature series using its own measured soil temperature and air temperature data. |
    | `repair_TS_periods()` | Replaces soil temperature values during specified problem periods. |
    | `estimate_active_ER_period()` | Finds the start and end of the active respiration season using nighttime NEE and temperature. |
    | `select_control_year()` | Chooses a reference year with representative soil temperature and good nighttime NEE coverage. |
    | `previous_mean()` | Averages the previous `n` observations, excluding the current one. A subfunction used in soil temperature estimate function |
    | `mark_period()` | Marks the start and end of the active season on a plot. |

1.  Data Preparation for the Estimates of Thermal Response Strength
-   `01_01_explore_new_sites.R`:
    -   Explore the availability of new FLUXNET Shuttle sites that may meet our site selection criteria
    
- `01_02a_filter_high_quality_night_respiration_EuroFlux.R`
    - Prepares data for fitting temperature–respiration curves for 11 sites.
    - Writes 11 gap-filled subhourly meteorology and NEE files (`*_ac.csv`) and 11 files with quality-screened measured nighttime NEE and associated meteorology (`*_nightNEE.csv`).
    - Writes one growing-season summary, `growing_season_feature_EuropFlux.csv`.

- `01_02b_filter_high_quality_night_respiration_AmeriFlux.R`
    - Prepares data for fitting temperature–respiration curves for 20 AmeriFlux BASE sites.
    - Writes 20 files of each type, `*_ac.csv` and `*_nightNEE.csv`.
    - Writes one growing-season summary, `growing_season_feature_AmeriFlux.csv`.

- `01_02c_filter_high_quality_night_respiration_FluxShuttle.R`
    - Prepares data for fitting temperature–respiration curves for 188 FLUXNET Shuttle sites in the current study.
    - Writes an estimated 188 files of each type, `*_ac.csv` and `*_nightNEE.csv`.
    - Writes one growing-season summary, `growing_season_feature_Shuttle.csv`. 

- `01_02d_filter_high_quality_night_respiration_self_compile.R`
    - Prepares data for fitting temperature–respiration curves for 3 sites with separately compiled flux data.
    - Writes 3 files of each type, `*_ac.csv` and `*_nightNEE.csv`.
    - Writes one growing-season summary, `growing_season_feature_self_compile.csv`.
    
2.  Calculate Thermal Response Strength (TAS) for All Sites

-   `02_01a_estimate_total_TAS_use_moving_window.R`:
    -   Estimates *total* thermal response strength in ecosystem respiration using moving window methods.
    -   Exports 2 csv files (outcome_siteyear_temp.csv and outcome_temp.csv) containing estimated *total* thermal response strength (TAS) for all sites.
-   `02_01b_estimate_direct_TAS_use_moving_window.R`:
    -   Estimates *direct* thermal response strength in ecosystem respiration using moving window methods.
    -   Exports 2 csv files (outcome_siteyear_temp_water_gpp.csv and outcome_temp_water_gpp.csv) containing estimated *direct* thermal response strength (TAS) for all sites.

-   `02_02_estimate_long-term_TAS_use_warming_trend.R`:
    -   For sites with >15-year measurements and significant warming trends, estimates the long-term trend of reference ecosystem respiration during each window. 
    -   Shows that overall trend of reference ecosystem respiration is strongly correlated to long-term GPP trends and *Total-TAS* we calculated, suggesting the influence of both substrate and total thermal response.  

-   `02_03_compare_different_TAS.R`:
    -   Explores how *total* and *direct* thermal response strengths vary with climate class and vegetation class.
    -   No export.
-   `02_04_simulation_test_identifiability_indirect_effects.R`:
    -   a simulation experiment to demonstrate that direct and indirect thermal responses can be disentangled with known contributions
    -   exports two csv files (simulation_identifiability_replications.csv and simulation_identifiability_summary.csv) containing parameter estimates of each replicate and summarized total, direct, indirect thermal response estimates of each scenario.
    -   exports one figure on identified direct and indirect effects in the figures folder (tas_identifiability_simulation.png)

3.  Identify Drivers of Total and Direct Thermal Response Strength

-   `03_01_prepare_data_for_driver_analysis.R`:
    -   Obtains environmental and biological conditions potentially affecting thermal response strength
    -   The information includes climate, soil organic carbon, and remotely sensed GPP, LAI, and vegetation index.
    -   Exports 1 csv file (acclimation_data.csv) containing climate, soil, and vegetation conditions at all sites.
-   `03_02_identify_thermal_response_driver.R`:
    -   Identifies drivers of direct and total thermal response strength using random forests.
    -   Exports 2 csv files. One records relative importance of predictors (varImp_plot.csv). The other contains data for making partial dependence plot (partial_plot.csv).

4.  Calculate Effects of Total Thermal Response on Future Ecosystem Respiration

-   `04_01_get_future_night_soil_temperature_GPP_change.R`:
    -   Estimates monthly nighttime air temperature change from the current (2000-2020) to the future (2041-2060) under medium emission scenario.
    -   Exports 1 csv file containing projected future changes in monthly nighttime air temperature at all sites (Tmin_month_ssp245_wc.csv).
    -   Extracts projected GPP change from the current (2000-2020) to the future (2041-2060) under medium emission scenario from earth system models.
    -   Exports 1 csv file containing projected future changes in GPP for each climate and vegetation class (GPP_change_ssp245_climate_IGBP.csv).
    
-   `04_02_thermal_response_effect_on_future_ecosystem_respiration.R`:
    -   Estimates the effects of *total* thermal responses on future (2041-2060) ecosystem respiration at all sites.
    -   Exports 1 csv file containing projected future nighttime ecosystem respiration, with and without considering thermal response strength (acclimation_data_future_ssp245.csv).

-   `04_03_upscale_thermal_acclimation_effect.R`:
    -   Upscale the effects of *total* thermal responses on future (2041-2060) ecosystem respiration to the global scale considering future GPP increase.
    -   Estimate the percent of future ER increases that can be compensated by *total* thermal responses.


## How to reproduce the workflow:

1.  Download all following raw data required for this project (All data have been uploaded on Zenodo with DOI: 10.5281/zenodo.18095996; please use data from the most recent release to match script updates).

-   raw eddy covariance data from FLUXNET2015, FLUXNET2020, FLUXNET07202025, and ICOS (Ecosystem final quality (L2) product in ETC-Archive format - release 2025-1)

-   ERA5-Land daily soil water content data in 1990-2024 for all sites

-   global soil carbon stock map from FAO soils portal

-   remotely sensed vegetation index (NDVI and EVI), gpp, lai, and fpar for all sites using site coordinates from NASA earth data

-   BADM Data Product of all AmeriFlux sites

-   future global climate data from worldclimate

-   global aridity index map


2.  Use the **site_info.csv** file in *data* folder to run every script.

-   This file includes basic information for each site, including lat, long, IGBP, climate class, availability of measured SWC, and key variable names in each raw flux file
-   It is pre-required to run all the workflows from the step 01_01.

3.  **cmdstanr** should be installed in order to run some scripts in the *workflows* folder. Please refer to this page for *cmdstanr* installment. <https://mc-stan.org/cmdstanr/articles/cmdstanr.html>

4.  The instruction of installing the package **amerifluxr**, as it was taken off CRAN: *devtools::install_github("chuhousen/amerifluxr")*

5.  Scripts in the *workflows* folder should be executed in numerical order. The scrips that share the same number but have different letters (e.g., 01_02a and 01_02b) can be run in parallel. Users can skip 01_01, 02_03 and 02_04 if they are not interested in exploring these additional analyses. 

6.  In the beginning of each script, it states the approximate time for running that script. The time is tested on a Macbook pro, so it may vary on different computers.

7.  In the following scripts: 02_01a, 02_01b, 03_01, and 03_02 users have the option to calculate *total* and *direct* thermal responses using either air temperature (temp_var = "TA") or soil temperature (temp_var = "TS"). The default one is soil temperature. 

8.  Scripts 02_01a and 02_01b need a few days to run on PC. New calculations were implemented on cluster. 

## Demonstration data and scripts for one site: US-Kon

Please refer to the *README* file in the "Demo_code_data_for_1site" folder.
