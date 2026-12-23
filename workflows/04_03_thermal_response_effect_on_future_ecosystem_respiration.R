# This script estimates the effects of total thermal responses on future ecosystem respiration
# Authors: Junna Wang, December, 2026

# It takes ~ 1 day to finish on Mac pro.  

library(librarian)
shelf(dplyr, ggplot2, caret, performance, zoo, bayesplot, brms, gslnls, lubridate)
rm(list=ls())


# WINDOW-FIRST CHANGE 1: Configure the number of reference years.
n_reference_years <- 3L                      # Choose 1L, 2L, or 3L
min_relative_night_coverage <- 0.80           # Fraction of best short-gap year's coverage
max_night_gap_days <- 14L                     # Additional years only


####################Attention: change this directory based on your own directory of raw data
# dir_rawdata <- '/Volumes/MaloneLab/Research/Stability_Project/Thermal_Acclimation'
# (or set the environment variable TAS_DIR_RAWDATA)
dir_rawdata <- Sys.getenv("TAS_DIR_RAWDATA", '/Volumes/WZZ_disk/Thermal_Acclimation')
####################End Attention
#
options(na.action = "na.omit")
#
# read data used for this module
feature_gs <- read.csv(file.path('data', 'growing_season_feature_EuropFlux.csv'))
feature_gs_AmeriFlux <- read.csv(file.path('data', 'growing_season_feature_AmeriFlux.csv'))
feature_gs_Shuttle <- read.csv(file.path('data', 'growing_season_feature_Shuttle.csv'))
feature_gs_Self_compile <- read.csv(file.path('data', 'growing_season_feature_self_compile.csv'))
#
feature_gs <- rbind(feature_gs, feature_gs_AmeriFlux, feature_gs_Shuttle, feature_gs_Self_compile)

# add an option of using TA or TS
# (environment variable TAS_TEMP_VAR, default "TS")
temp_var <- Sys.getenv("TAS_TEMP_VAR", "TS")
stopifnot(temp_var %in% c("TS", "TA"))

outcome <- read.csv(file.path("data", paste0(temp_var, "_outcome_temp.csv")))
acclimation <- read.csv(file.path("data", paste0(temp_var, "_acclimation_data.csv")))
#
Tmin_month <- read.csv(file.path('data', 'Tmin_month_ssp245_wc.csv'))
acclimation <- acclimation %>% left_join(Tmin_month, by='site_ID')

# WINDOW-FIRST CHANGE 2: Initialize missing projections and coverage diagnostics.
acclimation$TS_TA   <- 0            # conversion between TS and TA
acclimation$TSmin_c <- 0            # monthly min soil temperature change
acclimation$TSmin_c_gs <- 0         # gs: growing season
acclimation$NEE_night_mod_p <- NA_real_
acclimation$NEE_night_mod_f <- NA_real_
acclimation$NEE_night_mod_fa <- NA_real_
acclimation$NEE_night_mod_f_to_p_ratio <- NA_real_
acclimation$ER_reference_years <- NA_character_
acclimation$n_ER_reference_years <- 0L
acclimation$ER_projection_coverage <- NA_real_
acclimation$n_ER_projection_windows <- 0L

#
priors_temp <- brms::prior("normal(2, 5)", nlpar = "C0", lb = 0, ub = 10) +
  brms::prior("normal(0.1, 1)", nlpar = "alpha", lb = 0, ub = 0.2) + 
  brms::prior("normal(-0.001, 0.1)", nlpar = "beta", lb = -0.02, ub = 0.0)

frmu <- NEE ~ exp(alpha * TS + beta*TS^2) * C0
param <- alpha+beta+C0 ~ 1
priors <- priors_temp


source(file.path("workflows", "00_functions.R"))

# WINDOW-FIRST CHANGE 3: Rank complete growing seasons with the 02_01a helper.
reference_year_table <- function(ac, night, years, gStart, gEnd, control_year) {
  candidate_years <- ac %>%
    filter(growing_year %in% years, is.finite(DOY)) %>%
    summarise(first_DOY = min(DOY), last_DOY = max(DOY), .by = growing_year) %>%
    filter(first_DOY <= gStart, last_DOY >= gEnd) %>%
    pull(growing_year)
  season_temperature <- ac %>%
    filter(growing_year %in% candidate_years, between(DOY, gStart, gEnd)) %>%
    summarise(mean_TS = mean(TS), .by = growing_year)
  if (!any(is.finite(season_temperature$mean_TS))) return(tibble())

  selection <- select_control_year(
    ac, night, gStart, gEnd, candidate_years, long_gap_threshold = max_night_gap_days
  )
  yearly <- selection$yearly_table
  if (!control_year %in% yearly$growing_year) control_year <- selection$control_year

  yearly %>%
    mutate(
      is_control = growing_year == control_year,
      observed_night_fraction = if_else(
        expected_nights > 0L, observed_nights / expected_nights, NA_real_
      ),
      short_gap_coverage = coalesce(
        observed_night_fraction > 0 & max_gap_days <= max_night_gap_days &
          unknown_daytime_days == 0L,
        FALSE
      ),
      minimum_night_coverage = min_relative_night_coverage *
        max(c(0, observed_night_fraction[short_gap_coverage])),
      eligible_additional = short_gap_coverage &
        observed_night_fraction >= minimum_night_coverage
    ) %>%
    arrange(desc(is_control), temperature_distance, max_gap_days, gap_burden, growing_year) %>%
    mutate(selected = (is_control | eligible_additional) &
      cumsum(is_control | eligible_additional) <= n_reference_years)
}

# WINDOW-FIRST CHANGE 4: Fit and predict separately for each window-year.
fit_ER_window <- function(fit_data, present_TS, future_TS) {
  # Keep the CmdStan executable in the session cache and clean up each fit's CSVs.
  fit_dir <- tempfile("er_window_")
  dir.create(fit_dir)
  on.exit(unlink(fit_dir, recursive = TRUE), add = TRUE)
  mod <- brms::brm(
    brms::bf(frmu, param, nl = TRUE), prior = priors,
    data = fit_data, iter = 2000, cores = 4, chains = 4, backend = "cmdstanr",
    control = list(adapt_delta = 0.95, max_treedepth = 15),
    output_dir = fit_dir, refresh = 0
  )

  # WINDOW-FIRST CHANGE 4: Calculate only posterior means, in batches of 500 timestamps.
  temperature <- c(present_TS, future_TS)
  batches <- split(seq_along(temperature), ceiling(seq_along(temperature) / 500L))
  ER <- unlist(lapply(batches, function(batch) {
    draws <- brms::posterior_epred(mod, newdata = data.frame(TS = temperature[batch]))
    colMeans(draws)
  }), use.names = FALSE)
  n <- length(present_TS)
  list(present = ER[seq_len(n)], future = ER[n + seq_len(n)])
}

# WINDOW-FIRST CHANGE 5: Average paired reference years within each window.
summarise_ER_windows <- function(window_years) {
  window_years %>%
    summarise(
      n_reference_years = sum(status == "fitted"),
      n_timestamps = first(n_timestamps),
      present_ER = if (n_reference_years > 0L) mean(present_ER[status == "fitted"]) else NA_real_,
      future_ER = if (n_reference_years > 0L) mean(future_ER[status == "fitted"]) else NA_real_,
      .by = c(site_ID, window_start, window_end)
    ) %>%
    mutate(future_to_present = if_else(present_ER > 0, future_ER / present_ER, NA_real_))
}

year_selection <- list()
window_year_results <- list()
window_results <- list()
#
files  <- list.files(path = file.path(dir_rawdata, "RespirationData"), pattern = '_ac.csv$', full.names = FALSE)
# Parallel runs (workflows/04_03_parallel.sh): TAS_SITE runs the loop below for one site only and saves that site's
# results to TAS_OUT_DIR; TAS_0403_PARTS (a directory of such results) skips the loop and uses them instead.
tas_site <- Sys.getenv("TAS_SITE")
parts_dir <- Sys.getenv("TAS_0403_PARTS")
if (nzchar(tas_site)) files <- files[substring(files, 1, 6) == tas_site]
if (nzchar(parts_dir)) files <- character(0)
# WINDOW-FIRST CHANGE 6: Match raw files to sites in the projection and outcome tables.
for (i in seq_along(files)) {
  ###
  # i = 74
  name_site <- substring(files[i], 1, 6)
  print(paste0(i, name_site))
  #
  iacclimation <- which(acclimation$site_ID==name_site)
  #
  if (length(iacclimation) == 0L || !name_site %in% outcome$site_ID) next
  ac <- read.csv(file.path(dir_rawdata, "RespirationData", files[i]))
  #
  # use only the years with qualified data
  a_measure_night_complete <- read.csv(file.path(dir_rawdata, "RespirationData", paste0(name_site, "_nightNEE.csv")))
  gStart <- feature_gs$gStart[feature_gs$site_ID == name_site]
  gEnd <- feature_gs$gEnd[feature_gs$site_ID == name_site]
  control_year <- outcome$control_year[match(name_site, outcome$site_ID)]

  # recalculate TS_TA relationship using TA threshold
  if (temp_var == "TA") {
    acclimation$TS_TA[iacclimation] <- 1
    a_measure_night_complete$TS <- a_measure_night_complete$TA
    ac$TS <- ac$TA
  } else if (temp_var == "TS") {
    ac_model <- ac %>% mutate(time = as.POSIXct(sprintf("%04d-%02d-%02d %02d:%02d:00",
                                       YEAR, MONTH, DAY, HOUR, MINUTE), tz = "UTC")) %>% arrange(time)
    
    records_per_day <- round(86400 / median(diff(as.numeric(ac_model$time))))
    
    ac_model <- ac_model %>%
      mutate(
        TA_1day = previous_mean(TA, records_per_day),
        TA_8day = previous_mean(TA, 8 * records_per_day)
      ) %>%
      filter(if_all(c(TS, TA, TA_1day, TA_8day), is.finite))
    
    TS_model <- lm(TS ~ TA + TA_1day + TA_8day, data = ac_model)
    
    acclimation$TS_TA[iacclimation] <- sum(coef(TS_model)[c("TA", "TA_1day", "TA_8day")])
  }
  
  # WINDOW-FIRST CHANGE 7: Select reference years without removing partial years from the data.
  ac$growing_year <- with(ac, YEAR - as.integer(DOY > 366))
  night <- a_measure_night_complete %>%
    mutate(growing_year = YEAR - as.integer(DOY > 366)) %>%
    filter(is.finite(NEE))
  good_years <- sort(unique(night$growing_year))

  if (length(gStart) != 1L || length(gEnd) != 1L ||
      !is.finite(gStart) || !is.finite(gEnd) || gStart > gEnd) {
    warning(name_site, ": missing or invalid growing-season bounds.")
    next
  }

  selection <- reference_year_table(ac, night, good_years, gStart, gEnd, control_year)
  if (nrow(selection) == 0L) {
    warning(name_site, ": no complete reference year with growing-season temperature.")
    next
  }
  year_selection[[name_site]] <- mutate(selection, site_ID = name_site, .before = 1)
  reference_years <- selection$growing_year[selection$selected]
  if (length(reference_years) < n_reference_years) {
    message(name_site, ": using ", length(reference_years), " of ", n_reference_years,
            " requested reference years after the nighttime coverage check.")
  }
  night_by_year <- night %>%
    filter(growing_year %in% reference_years, is.finite(TS), TS > 1) %>%
    split(.$growing_year)

  # Build the historical temperature profile from all available study years.
  night_pattern <- ac %>%
    filter(YEAR %in% a_measure_night_complete$YEAR, !daytime) %>%
    group_by(DOY, HOUR, MINUTE, MONTH) %>%
    summarise(TAp=mean(TA, na.rm=T), TSp=mean(TS, na.rm=T), SWC=mean(SWC, na.rm=T), .groups = 'drop')
  # remove duplicate rows
  night_pattern  <- night_pattern[!duplicated(night_pattern[,c('DOY', 'HOUR', 'MINUTE')]), ]
  # WINDOW-FIRST CHANGE 8: Preserve the timestamp rows during interpolation.
  if (sum(is.na(night_pattern$TAp)) > 0) {
    night_pattern$TAp <- na.approx(night_pattern$TAp, na.rm = FALSE)
  }
  # deal with occasional TS missing cases
  if (sum(is.na(night_pattern$TSp)) > 0) {
    mod_lm <- lm(data=night_pattern, TSp ~ TAp)
    TSp_pred <- predict(mod_lm, night_pattern)
    night_pattern$TSp[is.na(night_pattern$TSp)] <- TSp_pred[is.na(night_pattern$TSp)]
  }
  #
  temp_change   <- data.frame(MONTH=1:12, TAmnc=as.numeric(acclimation[iacclimation, which(colnames(acclimation) %in% (paste0('Tmin', 1:12)))]))
  #
  night_pattern <- night_pattern %>% left_join(temp_change, by="MONTH")
  #
  night_pattern$TAf <- night_pattern$TAp + night_pattern$TAmnc
  night_pattern$TSf <- night_pattern$TSp + night_pattern$TAmnc * acclimation$TS_TA[iacclimation]
  #
  # WINDOW-FIRST CHANGE 9: Fit each window-year and record paired ER estimates.
  window_size <- 14L
  nwindow <- max(round((gEnd - gStart + 1) / window_size), 1L)
  nobs_threshold <- if (name_site %in% c("US-ICt", "US-ICh", "US-ICs", "CH-Dav", "US-Uaf")) 90L else 200L
  max_extension <- max(7L, 7L * (floor((gEnd - gStart) / 14L) + 1L))

  fit_rows <- vector("list", nwindow * length(reference_years))
  projection_rows <- with(night_pattern, between(DOY, gStart, gEnd) &
    is.finite(TSp) & TSp > 1 & is.finite(TSf))

  for (iwindow in seq_len(nwindow)) {
    window_start <- gStart + window_size * (iwindow - 1L)
    # Assign each timestamp to one prediction window. Fit buffers may overlap.
    window_end <- if (iwindow == nwindow) gEnd else gStart + window_size * iwindow - 1L
    id <- which(projection_rows & between(night_pattern$DOY, window_start, window_end))
    if (length(id) == 0L) next

    for (iyear in seq_along(reference_years)) {
      year <- reference_years[iyear]
      year_data <- night_by_year[[as.character(year)]]
      extend_days <- 7L
      fit_data <- year_data
      if (!is.null(year_data)) {
        repeat {
          fit_data <- filter(year_data, between(DOY, window_start - extend_days, window_end + extend_days))
          if (nrow(fit_data) >= nobs_threshold || extend_days >= max_extension) break
          extend_days <- extend_days + 7L
        }
      }
      enough_data <- NROW(fit_data) >= nobs_threshold && n_distinct(fit_data$TS) >= 3L
      status <- "insufficient_window_data"
      present_ER <- future_ER <- NA_real_

      if (enough_data) {
        ER <- fit_ER_window(fit_data, night_pattern$TSp[id], night_pattern$TSf[id])
        if (all(is.finite(ER$present) & is.finite(ER$future)) && mean(ER$present) > 0) {
          present_ER <- mean(ER$present)
          future_ER <- mean(ER$future)
          status <- "fitted"
        } else {
          status <- "invalid_predictions"
        }
      }

      fit_rows[[(iwindow - 1L) * length(reference_years) + iyear]] <- tibble(
        site_ID = name_site, window_start = window_start, window_end = window_end,
        reference_year = year, n_observations = NROW(fit_data),
        extend_days = extend_days, status = status, n_timestamps = length(id),
        present_ER = present_ER, future_ER = future_ER,
        future_to_present = future_ER / present_ER
      )
    }
  }

  # WINDOW-FIRST CHANGE 10: Weight window means by their nighttime timestamp counts.
  site_window_years <- bind_rows(fit_rows)
  if (nrow(site_window_years) > 0L) {
    site_windows <- summarise_ER_windows(site_window_years)
    window_year_results[[name_site]] <- site_window_years
    window_results[[name_site]] <- site_windows

    usable_windows <- filter(site_windows, n_reference_years > 0L)
    used_years <- site_window_years %>%
      filter(status == "fitted") %>%
      pull(reference_year) %>%
      unique()

    acclimation$n_ER_projection_windows[iacclimation] <- nrow(usable_windows)
    acclimation$n_ER_reference_years[iacclimation] <- length(used_years)
    acclimation$ER_projection_coverage[iacclimation] <-
      sum(usable_windows$n_timestamps) / sum(site_windows$n_timestamps)

    if (nrow(usable_windows) > 0L) {
      acclimation$ER_reference_years[iacclimation] <- paste(used_years, collapse = ", ")
      present_ER <- weighted.mean(usable_windows$present_ER, usable_windows$n_timestamps)
      future_ER <- weighted.mean(usable_windows$future_ER, usable_windows$n_timestamps)
      acclimation$NEE_night_mod_p[iacclimation] <- present_ER
      acclimation$NEE_night_mod_f[iacclimation] <- future_ER
      acclimation$NEE_night_mod_f_to_p_ratio[iacclimation] <- future_ER / present_ER
    }
  }

  NEE_gs <- acclimation$NEE_night_mod_f[iacclimation]
  acclimation$TSmin_c[iacclimation] <- mean(temp_change$TAmnc) * acclimation$TS_TA[iacclimation]
  acclimation$TSmin_c_gs[iacclimation] <- mean(night_pattern$TAmnc[night_pattern$DOY >= gStart & night_pattern$DOY <= gEnd], na.rm=T) * acclimation$TS_TA[iacclimation]
  acclimation$NEE_night_mod_fa[iacclimation] <- NEE_gs * exp(acclimation$TAS_tot[iacclimation] * acclimation$TSmin_c_gs[iacclimation])
}
#

# the columns the loop above sets for each site
site_columns <- c("TS_TA", "TSmin_c", "TSmin_c_gs", "NEE_night_mod_p", "NEE_night_mod_f", "NEE_night_mod_fa",
                  "NEE_night_mod_f_to_p_ratio", "ER_reference_years", "n_ER_reference_years",
                  "ER_projection_coverage", "n_ER_projection_windows")
if (nzchar(tas_site)) {
  # one site of a parallel run: save its rows (none if it is not in the projection table) and stop here
  out_dir <- Sys.getenv("TAS_OUT_DIR", "_04_03_parallel")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(site_ID = tas_site, temp_var = temp_var,
         rows = acclimation[acclimation$site_ID == tas_site, c("site_ID", site_columns)],
         year_selection = year_selection, window_year_results = window_year_results, window_results = window_results),
    file.path(out_dir, paste0(tas_site, ".rds"))
  )
  graphics.off()
  quit(save = "no")
}
if (nzchar(parts_dir)) {
  # combine of a parallel run: the per-site results in place of the loop
  for (part_file in list.files(parts_dir, pattern = "[.]rds$", full.names = TRUE)) {
    part <- readRDS(part_file)
    stopifnot(part$temp_var == temp_var)
    for (j in seq_len(nrow(part$rows))) {
      acclimation[acclimation$site_ID == part$rows$site_ID[j], site_columns] <- part$rows[j, site_columns]
    }
  }
}

###################adding long-term effect correction##########
# acclimation <- read.csv(file.path("data", "TS_acclimation_data_future_ssp245.csv"))
# acclimation <- acclimation %>% select(-any_of(c("GPP_ratio_mean", "lnGPP_change", "lnRECO_change_remaining_pred",
#                                                 "RECO_change_remaining_pred", "RECO_change_longterm", "RECO_change_longterm_a")))

acclimation <- acclimation %>% 
  mutate(
    Climate_class_new = case_when(
      Climate_class %in% c("BSk", "BSh", "BWk", "BWh") ~ "Arid & semi-arid",
      Climate_class %in% c("Csb", "Csa") ~ "Mediterranean",
      Climate_class %in% c("Am", "Af", "Aw") ~ "Tropical",
      Climate_class %in% c("Cfa", "Cfb", "Cfc", "Cwa") ~ "Subtropical",
      Climate_class %in% c("Dfa", "Dfb", "Dwa", "Dwb", "Dsa") ~ "Continental",
      Climate_class %in% c("Dfc", "Dfd", "Dwc") ~ "Subarctic",
      Climate_class == "ET" ~ "Polar",
      TRUE ~ as.character(Climate_class)
    )
  ) %>%
  mutate(IGBP_new = case_when(IGBP %in% c("CSH") ~ 'CSH', IGBP %in% c("DBF") ~ 'DBF', IGBP %in% c("DNF") ~ 'DNF', IGBP %in% c("EBF") ~ 'EBF',
                              IGBP %in% c("ENF") ~ 'ENF', IGBP %in% c("GRA") ~ 'GRA', IGBP %in% c("MF") ~ 'MF', IGBP %in% c("OSH") ~ 'OSH', 
                              IGBP %in% c("SAV", "WSA") ~ 'SAV_WSA', IGBP %in% c("WET") ~ 'WET'))

GPP_change <- read.csv(file.path("data", "GPP_change_ssp245_climate_IGBP.csv"))

acclimation <- acclimation %>% left_join(GPP_change[, c("Climate_class_new", "IGBP_new", "GPP_ratio_mean")], by = c("Climate_class_new", "IGBP_new")) %>%
  mutate(lnGPP_change = log(GPP_ratio_mean))
  
  
# adding a decadal correction
outcome_siteperiod <- read.csv(file.path("data", paste0(temp_var, "_outcome_siteperiod_longterm.csv")))
# outcome_siteperiod <- outcome_siteperiod %>% filter(nyear_TAS >= 20 & nyear_GPP >= 15)

# outcome_siteperiod$Climate_class_new[outcome_siteperiod$Climate_class_new == "Subarctic"] <- "Continental"
#
outcome_siteperiod$lnRECO_change <- outcome_siteperiod$lnRECO_trend * outcome_siteperiod$nyear_TAS
outcome_siteperiod$lnGPP_change <- outcome_siteperiod$lnGPP_trend * outcome_siteperiod$nyear_TAS
outcome_siteperiod$lnER_warming <- outcome_siteperiod$lnER_warming_10yr * outcome_siteperiod$nyear_TAS / 10.0
outcome_siteperiod$dT <- outcome_siteperiod$warming_rate_TA * outcome_siteperiod$nyear_TAS
if (temp_var == "TS") {
  outcome_siteperiod$dT <- outcome_siteperiod$dT * outcome_siteperiod$TS_TA
}
outcome_siteperiod$TAS_tot_warming <- outcome_siteperiod$TAS_tot * outcome_siteperiod$dT

outcome_siteperiod$lnRECO_change_remaining <- outcome_siteperiod$lnRECO_change - outcome_siteperiod$lnER_warming - outcome_siteperiod$TAS_tot_warming
fit_remaining <- lm(data = outcome_siteperiod, lnRECO_change_remaining ~ lnGPP_change + 0) 
summary(fit_remaining)
table(outcome_siteperiod$Climate_class_new)

acclimation$lnRECO_change_remaining_pred <- predict(fit_remaining, newdata = acclimation, na.action = na.pass)


# # only the slope of lnGPP_change, intercepts for Arid & semi-arid, and Continental are significant. 
# # intercepts for other climates are nonsignificant due to inadequate data. We thus used 0 intercept for other climates
# 
# 
# ## classify other climates without enough observations as the polar climate  
# is_polar <- acclimation$Climate_class_new %in% c("Polar", "Subarctic", "Tropical", "Arid & semi-arid")  # 
# 
# acclimation$lnRECO_change_remaining_pred <- NA_real_
# 
# # Use the fitted model for other climate classes.
# acclimation$lnRECO_change_remaining_pred[!is_polar] <- predict(
#   fit_remaining,
#   newdata = acclimation[!is_polar, , drop = FALSE],
#   na.action = na.pass
# )
# 
# # For climates with < 3 long-term sites, we assumed beta is 1, as in tropics (major ER emitter), ER closely tracks GPP. 
# beta_gpp_by_climate <- c(
#   Polar     = 1.0,
#   Subarctic = 1.0,
#   Tropical  = 1.0,
#   "Arid & semi-arid" = 1.0
# )
# 
# climate <- as.character(acclimation$Climate_class_new)
# acclimation$lnRECO_change_remaining_pred[is_polar] <- beta_gpp_by_climate[climate[is_polar]] * acclimation$lnGPP_change[is_polar]

acclimation$RECO_change_remaining_pred <- exp(acclimation$lnRECO_change_remaining_pred)

acclimation$RECO_change_longterm <- acclimation$RECO_change_remaining_pred * acclimation$NEE_night_mod_f_to_p_ratio

acclimation$RECO_change_longterm_a <- acclimation$RECO_change_longterm * acclimation$NEE_night_mod_fa / acclimation$NEE_night_mod_f
  
write.csv(acclimation, file=file.path('data', paste0(temp_var, '_acclimation_data_future_ssp245.csv')), row.names = FALSE)
