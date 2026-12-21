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
    -   Estimates *total* thermal response strength in ecosystem respiration using moving windows and an AR(1) regression.
    -   Exports `<temp_var>_outcome_siteyear_temp.csv` and `<temp_var>_outcome_temp.csv`.
-   `02_01b_estimate_direct_TAS_use_moving_window.R`:
    -   Estimates *direct* thermal response strength using moving windows, accounting for soil moisture and productivity.
    -   Exports `<temp_var>_outcome_siteyear_temp_water_gpp.csv` and `<temp_var>_outcome_temp_water_gpp.csv`.
-   `02_01_tas_parallel.sh` and `02_01_tas_parallel_combine.R`:
    -   Run site-level TAS calculations in parallel on a Slurm cluster and combine the outputs into the same four tables for each temperature variable.
-   `02_02_compare_different_TAS.R`:
    -   Explores how *total* and *direct* thermal response strengths vary with climate and vegetation class using soil temperature.
    -   No export.
-   `02_03_simulation_test_identifiability_indirect_effects.R`:
    -   Conducts a simulation experiment to test whether direct and indirect thermal responses can be disentangled when their contributions are known.
    -   Exports `simulation_identifiability_replications.csv`, `simulation_identifiability_summary.csv`, and `tas_identifiability_simulation.png`.

3.  Identify Drivers of Total and Direct Thermal Response Strength

-   `03_01_prepare_data_for_driver_analysis.R`:
    -   Obtains environmental and biological conditions potentially affecting thermal response strength, including climate, soil organic carbon, remotely sensed GPP, LAI, and vegetation indices.
    -   Exports `<temp_var>_acclimation_data.csv`.
-   `03_02_identify_thermal_response_driver.R`:
    -   Identifies drivers of direct and total thermal response strength using random forests.
    -   Exports `<temp_var>_varImp_plot.csv` and `<temp_var>_partial_plot.csv`.

4.  Calculate Effects of Total Thermal Response on Future Ecosystem Respiration

-   `04_01_get_future_night_soil_temperature_GPP_change.R`:
    -   Estimates changes in monthly minimum air temperature at all sites under SSP245 for 2041–2060 relative to the baseline climatology.
    -   Calculates GPP change between 2001–2020 and 2041–2060 for seven climate classes and natural vegetation classes using eight CMIP6 Earth system models.
    -   Exports `Tmin_month_ssp245_wc.csv` and `GPP_change_ssp245_climate_IGBP.csv`.
-   `04_02_estimate_long-term_ER_change_under_past_warming.R`:
    -   Identifies sites with at least 15 years of TAS data and significant annual air-temperature trends, and estimates long-term trends in reference ER, GPP, RECO, NEE, and GOSIF.
    -   Combines annual FLUXNET Shuttle fluxes with previously compiled annual flux data, giving priority to Shuttle where available.
    -   Estimates the ER change attributable to 3 factors: 1) concurrent GPP change; 2) *total* TAS; and 3) short-term warming-induced ER change at biweekly to monthly timescales obtained using fitted reference-year temperature–ER curves.
    -   Exports `<temp_var>_outcome_siteperiod_longterm.csv`.
-   `04_03_thermal_response_effect_on_future_ecosystem_respiration.R`:
    -   Projects future ER at each study site under SSP245, using temperature–ER curves fitted separately for selected reference years and averaging paired predictions within each moving window.
    -   Accounts for the projected GPP change and the long-term GPP change~ER change relationships estimated in `04_02`.
    -   Exports `<temp_var>_acclimation_data_future_ssp245.csv` with future ER under different thermal-response scenarios.
-   `04_04_upscale_thermal_acclimation_effect.R`:
    -   Upscales future ER changes across represented natural climate–vegetation classes using area-integrated ER (GPP + NEE) for 2012–2021 as weights.
    -   Pools tropical evergreen broadleaf forests, savannas, and woody savannas and estimates the fraction of future ER change compensated by total thermal responses.
    -   Exports `<temp_var>_global_TAS_effect_on_ER_by_climate_igbp.csv`, including a global summary row and uncertainty estimates.


## How to reproduce the workflow:

1.  Download all following raw data required for this project (All data have been uploaded on Zenodo with DOI: 10.5281/zenodo.18095996; please use data from the most recent release to match script updates).

-   raw eddy covariance data from FLUXNET Shuttle, EuroFlux, AmeriFlux BASE, and separately compiled flux data, including annual Shuttle files for the long-term analysis

-   ERA5-Land daily soil water content data in 1990–2025 for all sites, plus annual ERA5 air temperature for non-Shuttle sites

-   global soil carbon stock map from FAO soils portal

-   remotely sensed vegetation index (NDVI and EVI), gpp, lai, and fpar for all sites using site coordinates from NASA earth data

-   BADM Data Product of all AmeriFlux sites

-   future global climate data from WorldClim (monthly minimum temperature)

-   global aridity index map

-   monthly CMIP6 GPP (Lmon, historical and SSP245) from the eight models specified in `04_01`, in `cmip6_gpp_netcdf/historical` and `cmip6_gpp_netcdf/ssp245`

-   global Köppen–Geiger climate map (`koppen_geiger_0p00833333.tif`) and IGBP land-cover map (`968_Land_Cover_Class_0.25degree.nc`)

-   previously compiled annual flux data (`a_YY_carbon_flux_all.csv`), used to fill gaps in annual Shuttle data

-   additional inputs in `data/` for the long-term analysis and upscaling (`GOSIF_annual_3x3_49sites.csv`, `era5_annual_TA_non_shuttle_2000_2025.csv`, `GPP_annual_2012_2021.tif`, and `NEE_annual_2012_2021.tif`)


2.  Use the **site_info.csv** file in *data* folder to run every script.

-   This file includes basic information for each site, including lat, long, IGBP, climate class, availability of measured SWC, and key variable names in each raw flux file
-   It is pre-required to run all the workflows from the step 01_01.

3.  **cmdstanr** should be installed in order to run some scripts in the *workflows* folder. Please refer to this page for *cmdstanr* installment. <https://mc-stan.org/cmdstanr/articles/cmdstanr.html>

4.  The instruction of installing the package **amerifluxr**, as it was taken off CRAN: *devtools::install_github("chuhousen/amerifluxr")*

5.  Scripts in the *workflows* folder should be executed in numerical order. The scripts that share the same number but have different letters (e.g., 01_02a and 01_02b) can be run in parallel. Users can skip 01_01, 02_02 and 02_03 if they are not interested in exploring these additional analyses. 

6.  In the beginning of each script, it states the approximate time for running that script. The time is tested on a Macbook pro, so it may vary on different computers.

7.  Run the scripts from the repository root and set `TAS_DIR_RAWDATA` to the raw-data directory where supported. Use the same temperature variable throughout steps 02–04. The output filename prefix `<temp_var>` is `TS` for soil temperature or `TA` for air temperature.

    -   Set `TAS_TEMP_VAR` to `TS` or `TA` when running 02_01a, 02_01b, 03_01, 03_02, 04_02, 04_03, and 04_04. The default is `TS`.

8.  Scripts 02_01a and 02_01b can take several days on a personal computer. They may also be run as site-level Slurm array jobs. For example, from the repository root:

    ```sh
    TAS_DIR_RAWDATA=/path/to/rawdata bash workflows/02_01_tas_parallel.sh submit
    bash workflows/02_01_tas_parallel.sh combine
    ```

    Run the combine command after all tasks have finished.


## Demonstration data and scripts for one site: US-Kon

Please refer to the *README* file in the "Demo_code_data_for_1site" folder.
