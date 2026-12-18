library(librarian)
shelf(dplyr, lubridate, gslnls, caret, performance, ggpubr, ggplot2, zoo, bayesplot, brms, nlme, trend, ggpmisc)
rm(list=ls())

set.seed(123)
####################Attention: change this directory based on your own directory of raw data
# dir_rawdata <- '/Volumes/MaloneLab/Research/Stability_Project/Thermal_Acclimation'
# (or set the environment variable TAS_DIR_RAWDATA)
dir_rawdata <- Sys.getenv("TAS_DIR_RAWDATA", '/Volumes/WZZ_disk/Thermal_Acclimation')
# dir_rawdata <- '/Users/junnawang/YaleLab/data_server'
####################End Attention

site_info <- read.csv(file.path('data', 'site_info.csv'))

feature_gs <- read.csv(file.path('data', 'growing_season_feature_EuropFlux.csv'))
feature_gs_AmeriFlux <- read.csv(file.path('data', 'growing_season_feature_AmeriFlux.csv'))
feature_gs_Shuttle <- read.csv(file.path('data', 'growing_season_feature_Shuttle.csv'))
feature_gs_Self_compile <- read.csv(file.path('data', 'growing_season_feature_self_compile.csv'))

feature_gs <- rbind(feature_gs, feature_gs_AmeriFlux, feature_gs_Shuttle, feature_gs_Self_compile)


outcome_siteyear <- read.csv(file.path("data", "TS_outcome_siteyear_temp.csv"))
outcome <- read.csv(file.path("data", "TS_outcome_temp.csv"))


outcome_siteperiod <- data.frame()

#----------------------------
data_acclimation <- read.csv(file.path("data", "acclimation_data_future_ssp245.csv"))

nyear_total = 15

warming_sites <- data_acclimation %>% filter(warm_rate > 0 & warm_ratep < 0.05) %>% pull(site_ID)

warming_sites <- feature_gs %>% filter(site_ID %in% warming_sites & nyear >= nyear_total) %>% pull(site_ID)
# 32 sites


shuttle_dir <- file.path(dir_rawdata, "SiteData", "FLUXNET_Shuttle09102026", "unzip")

if (!dir.exists(shuttle_dir)) {
  stop("Shuttle directory is unavailable: ", shuttle_dir)
}

annual_files <- list.files(
  shuttle_dir,
  pattern = "_FLUXNET_FLUXMET_YY_.*[.]csv$",
  full.names = TRUE,
  recursive = TRUE
)
annual_files <- annual_files[!startsWith(basename(annual_files), "._")]

metrics <- c("GPP_NT", "RECO_NT", "GPP_DT", "RECO_DT", "NEE")
missing_values <- c("", "NA", "-9999", "-9999.0")

read_shuttle_annual <- function(site) {
  files <- annual_files[
    grepl(
      paste0("_", site, "_FLUXNET_FLUXMET_YY_"),
      basename(annual_files),
      fixed = TRUE
    )
  ]
  
  if (length(files) == 0L) return(NULL)
  if (length(files) > 1L) stop("Multiple annual Shuttle files for ", site)
  
  d <- read.csv(files, na.strings = missing_values)
  out <- tibble(
    site_ID = rep(site, nrow(d)),
    YEAR = as.integer(d$TIMESTAMP)
  )
  
  get_column <- function(name) {
    if (name %in% names(d)) d[[name]] else rep(NA_real_, nrow(d))
  }
  
  for (metric in metrics) {
    vut <- get_column(paste0(metric, "_VUT_REF"))
    cut <- get_column(paste0(metric, "_CUT_REF"))
    
    out[[metric]] <- case_when(
      is.finite(vut) ~ vut,
      is.finite(cut) ~ cut
    )
  }
  
  out
}

# Use a partitioning method only when it supplies both GPP and RECO.
combine_annual_flux_pair <- function(data) {
  data %>%
    mutate(
      dt_ok = is.finite(GPP_DT) & is.finite(RECO_DT),
      nt_ok = is.finite(GPP_NT) & is.finite(RECO_NT),
      GPP = case_when(
        dt_ok & nt_ok ~ (GPP_DT + GPP_NT) / 2,
        dt_ok ~ GPP_DT,
        nt_ok ~ GPP_NT
      ),
      RECO = case_when(
        dt_ok & nt_ok ~ (RECO_DT + RECO_NT) / 2,
        dt_ok ~ RECO_DT,
        nt_ok ~ RECO_NT
      ),
      partition_method = case_when(
        dt_ok & nt_ok ~ "DT+NT",
        dt_ok ~ "DT",
        nt_ok ~ "NT"
      )
    )
}

empty_shuttle <- tibble(
  site_ID = character(),
  YEAR = integer(),
  GPP_NT = double(),
  RECO_NT = double(),
  GPP_DT = double(),
  RECO_DT = double(),
  NEE = double()
)

shuttle_yearly <- bind_rows(
  empty_shuttle,
  lapply(unique(warming_sites), read_shuttle_annual)
) %>%
  combine_annual_flux_pair() %>%
  select(site_ID, YEAR, GPP, RECO, partition_method, NEE)

previous_yearly <- read.csv(
  file.path(dir_rawdata, "a_YY_carbon_flux_all.csv"),
  na.strings = missing_values) %>%
  filter(site_ID %in% warming_sites) %>%
  transmute(
    site_ID,
    YEAR = as.integer(TIMESTAMP),
    NEE = if_else(is.finite(NEE_VUT_REF), NEE_VUT_REF, NA_real_),
    GPP_NT = GPP_NT_VUT_REF,
    RECO_NT = RECO_NT_VUT_REF,
    GPP_DT = GPP_DT_VUT_REF,
    RECO_DT = RECO_DT_VUT_REF
  ) %>%
  combine_annual_flux_pair() %>%
  select(site_ID, YEAR, GPP, RECO, partition_method, NEE)

annual_key <- c("site_ID", "YEAR")

stopifnot(
  !anyNA(shuttle_yearly[annual_key]),
  !anyNA(previous_yearly[annual_key]),
  !anyDuplicated(shuttle_yearly[annual_key]),
  !anyDuplicated(previous_yearly[annual_key])
)

annual_flux_yearly <- full_join(
  shuttle_yearly,
  previous_yearly,
  by = annual_key,
  suffix = c("_shuttle", "_previous")
) %>%
  mutate(
    use_shuttle = is.finite(GPP_shuttle) & is.finite(RECO_shuttle),
    use_previous = is.finite(GPP_previous) & is.finite(RECO_previous)
  ) %>%
  transmute(
    site_ID,
    YEAR,
    NEE = coalesce(NEE_shuttle, NEE_previous),
    GPP = case_when(
      use_shuttle ~ GPP_shuttle,
      use_previous ~ GPP_previous
    ),
    RECO = case_when(
      use_shuttle ~ RECO_shuttle,
      use_previous ~ RECO_previous
    ),
    flux_source = case_when(
      use_shuttle ~ "FLUXNET_Shuttle",
      use_previous ~ "previous"
    ),
    partition_method = case_when(
      use_shuttle ~ partition_method_shuttle,
      use_previous ~ partition_method_previous
    )
  ) %>%
  arrange(site_ID, YEAR)

annual_flux_sites <- unique(
  annual_flux_yearly$site_ID[!is.na(annual_flux_yearly$flux_source)]
)

coverage <- annual_flux_yearly %>%
  group_by(flux_source) %>%
  summarise(
    sites = n_distinct(site_ID),
    site_years = n(),
    .groups = "drop"
  )

#-------------------------------------------------------------------------------
library(mblm)
cal_sens_slope <- function(time, y) {
  keep <- is.finite(y) & is.finite(time)
  time <- time[keep]
  y <- y[keep]
  
  if (length(unique(time)) < 2L) {
    return(c(slope = NA_real_, p_value = NA_real_))
  }
  
  model <- mblm::mblm(y ~ time, repeated = FALSE)
  tab <- suppressWarnings(coef(summary(model)))
  
  c(slope = tab["time", "Estimate"], p_value = tab["time", "Pr(>|V|)"])
}

#-------------------------------------------------------------------------------


for (id in 1:length(warming_sites)) {
  # 
  name_site <- warming_sites[id]
  #
  path <- file.path(dir_rawdata, "RespirationData", paste0(name_site, '_nightNEE.csv'))
  if (file.exists(path)) {
    a_measure_night_complete <- read.csv(path)
    ac <- read.csv(file.path(dir_rawdata, "RespirationData", paste0(name_site, '_ac.csv')))
  }  
  
  #
  df_site_period_window <- outcome_siteyear %>% filter(site_ID == name_site)

  if (length(unique(df_site_period_window$growing_year)) < nyear_total) { next }
  
  
  plot <- df_site_period_window %>% 
    ggplot(aes(x = growing_year, y = lnRatio, col = window)) +
    geom_point() +
    #    geom_smooth(method = 'lm') +
    labs(title = paste0(name_site, "-period window method"), y = "log(ERref of each period / ERref at first period)")
  #
  print(plot)
  
  #
  df_warming <- ac %>% filter(YEAR %in% unique(a_measure_night_complete$YEAR)) %>%    # filter(between(DOY, gStart, gEnd)) %>% 
    group_by(YEAR) %>% summarise(TA = mean(TA, na.rm = T), TS = mean(TS, na.rm = T), .groups = 'drop')
  warming_rate <- summary(lm(data = df_warming, TA ~ YEAR))$coefficients["YEAR","Estimate"]
  # IT-Ren warms fast. growing_year   0.04736    0.01961   2.415   0.0273 *
  
  
  mod <- lmerTest::lmer(lnRatio ~ growing_year + (1|window), data=df_site_period_window)
  outcome_siteperiod[id, "site_ID"] <- name_site
  outcome_siteperiod[id, "Climate_class"] <- site_info$Climate_class[site_info$site_ID == name_site]
  outcome_siteperiod[id, "IGBP"] <- site_info$IGBP[site_info$site_ID == name_site]
  outcome_siteperiod[id, "nyear_TAS"] <- length(unique(df_site_period_window$growing_year))
  
  outcome_siteperiod[id, c("TAS_yearly", "TASp_yearly")] <- coef(summary(mod))["growing_year", c("Estimate", "Pr(>|t|)")]
  outcome_siteperiod[id, c("TAS_warming")] <- outcome_siteperiod[id, c("TAS_yearly")] / warming_rate      # this is very high. 
  outcome_siteperiod[id, c("warming_rate")] <- warming_rate      # this is very high. 
  
  
  ggplot(data = df_warming, aes(x = YEAR, y = TA)) +
    geom_point() +
    geom_smooth(method = "lm") +
    labs(x = "Year", y = "Growing-season air temperature", title = name_site) +
    theme_classic()
  
  if (name_site %in% annual_flux_sites) {
    control_year <- outcome$control_year[match(name_site, outcome$site_ID)]
    #
    shuttle_yearly_site <- annual_flux_yearly %>% filter(site_ID == name_site) %>% filter(!is.na(GPP))
    # being specific about this site, because its default control year has extremely low GPP
    if (name_site == "US-NC2") {
      control_year <- shuttle_yearly_site$YEAR[which.min(abs(shuttle_yearly_site$GPP - median(shuttle_yearly_site$GPP, na.rm = TRUE)))]
    }
    outcome_siteperiod[id, "nyear_GPP"] <- n_distinct(unique(shuttle_yearly_site$GPP))
    #
    GPP_control <- shuttle_yearly_site$GPP[match(control_year, shuttle_yearly_site$YEAR)]
    RECO_control <- shuttle_yearly_site$RECO[match(control_year, shuttle_yearly_site$YEAR)]
    NEE_control <- shuttle_yearly_site$NEE[match(control_year, shuttle_yearly_site$YEAR)]
    
    if (is.na(GPP_control)) {
      GPP_control <- median(shuttle_yearly_site$GPP, na.rm = T)
      RECO_control <- median(shuttle_yearly_site$RECO, na.rm = T)
    }
    if (!is.finite(NEE_control)) {
      NEE_control <- median(shuttle_yearly_site$NEE, na.rm = TRUE)
    }
    
    shuttle_yearly_site$lnGPP <- log(shuttle_yearly_site$GPP / GPP_control)
    shuttle_yearly_site$lnRECO <- log(shuttle_yearly_site$RECO / RECO_control)
    shuttle_yearly_site$lnNEE <- (shuttle_yearly_site$NEE - NEE_control) / GPP_control
    
    
    # skip a year, if not enough observations
    growing_years_selected <- df_site_period_window %>% filter(!is.na(lnRatio)) %>%
      group_by(growing_year) %>% summarise(nwindow = n_distinct(window, na.rm = TRUE), .groups = "drop") %>%
      filter(nwindow > outcome$nwindow[match(name_site, outcome$site_ID)] * 0.5) %>% 
      pull(growing_year)
    df_site_period_window <- df_site_period_window %>% filter(growing_year %in% growing_years_selected)
    
    #
    comparison <- df_site_period_window %>%
      group_by(site_ID, growing_year) %>%
      summarise(lnRatio = mean(lnRatio, na.rm = TRUE), .groups = "drop") %>%        # mean or median. 
      left_join(
        select(shuttle_yearly_site, site_ID, YEAR, lnGPP, lnRECO, lnNEE),
        by = c("site_ID", "growing_year" = "YEAR")
      )
    
    #
    comparison <- comparison %>% mutate(diff_lnRECO_lnRatio = lnRECO - lnRatio,
                                        diff_lnRatio_lnGPP = lnRatio - lnGPP,
                                        diff_lnRECO_lnGPP = lnRECO - lnGPP)
    #
    if (any(is.finite(comparison$lnRatio) & is.finite(comparison$lnGPP))) {
      d <- comparison[order(comparison$growing_year), ]
      
      cols <- c("lnRatio", "lnGPP", "lnRECO")
      colors <- c("black", "steelblue", "darkorange")
      
      matplot(
        d$growing_year, as.matrix(d[cols]),
        type = "l", lty = 1, lwd = 2, col = colors,
        xlab = "Growing year",
        ylab = "Log ratio to control year",
        main = name_site
      )
      
      abline(h = 0, col = "grey70", lty = 2)
      
      legend(
        "topleft",
        legend = c("ERref", "GPP", "RECO"),
        col = colors, lty = 1, lwd = 2, bty = "n"
      )
      
      #
      plot(comparison$lnGPP, comparison$lnRatio, 
           xlab = "Log relative annual GPP",
           ylab = "Log relative ERref",
           main = name_site)
      #
      plot(comparison$lnGPP, comparison$lnRECO, 
           xlab = "Log relative annual GPP",
           ylab = "Log relative annual RECO",
           main = name_site)
    }
    
    # s <- summary(lm(data = comparison, lnRatio - lnGPP ~ growing_year + 0))
    # outcome_siteperiod[id, c("lnRatio_lnGPP")] <- s$coefficients["lnGPP", "Estimate"]
    # outcome_siteperiod[id, c("lnRatio_lnGPPp")] <- s$coefficients["lnGPP", "Pr(>|t|)"]
    # outcome_siteperiod[id, c("lnRatio_lnGPP_R2")] <- s$r.squared
    #
    outcome_siteperiod[id, c("lnRatio_lnGPP_trend", "lnRatio_lnGPP_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$diff_lnRatio_lnGPP)
    #
    outcome_siteperiod[id, c("lnRECO_lnGPP_trend", "lnRECO_lnGPP_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$diff_lnRECO_lnGPP)
    #
    outcome_siteperiod[id, c("lnRECO_lnRatio_trend", "lnRECO_lnRatio_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$lnRECO - comparison$lnRatio)
    #
    outcome_siteperiod[id, c("lnRatio_lnGPP_TAS")] <- outcome_siteperiod[id, c("lnRatio_lnGPP_trend")] / warming_rate + outcome$TAS[outcome$site_ID == name_site]
    #
    outcome_siteperiod[id, c("TAS_tot")] <- data_acclimation$TAS_tot[data_acclimation$site_ID == name_site]
    outcome_siteperiod[id, c("TAS")] <- data_acclimation$TAS[data_acclimation$site_ID == name_site]
    #
    outcome_siteperiod[id, c("lnGPP_trend", "lnGPP_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$lnGPP)
    #
    outcome_siteperiod[id, c("lnRECO_trend", "lnRECO_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$lnRECO)
    #
    outcome_siteperiod[id, c("lnNEE_trend", "lnNEE_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$lnNEE)
  }

}


# ---- Added block: direct nighttime ER response to ten years of warming ----
# Move this entire block together. It uses the site's warming_rate calculated
# above and adds the log of the historical-ER-weighted window ratio.
n_curve_years <- 3L                   # Choose 1L, 3L, or 5L
stopifnot(n_curve_years %in% c(1L, 3L, 5L))

fit_warming_ER_curve <- function(d) {
  # Same nonlinear soil-temperature response and priors as 04_02_new.R.
  brms::brm(
    brms::bf(NEE ~ C0 * exp(alpha * TS + beta * TS^2),
             alpha + beta + C0 ~ 1, nl = TRUE),
    data = d,
    prior = c(
      brms::prior(normal(2, 5), nlpar = "C0", lb = 0, ub = 10),
      brms::prior(normal(0.1, 1), nlpar = "alpha", lb = 0, ub = 0.2),
      brms::prior(normal(-0.001, 0.1), nlpar = "beta", lb = -0.02, ub = 0)
    ),
    iter = 2000, chains = 4, cores = 4, backend = "cmdstanr",
    control = list(adapt_delta = 0.95, max_treedepth = 15),
    refresh = 0
  )
}

warming_ER_10yr <- function(site, warming_rate) {
  if (!is.finite(warming_rate)) stop("Missing annual air warming rate.")
  read_site <- function(suffix) {
    read.csv(file.path(dir_rawdata, "RespirationData", paste0(site, suffix)),
             na.strings = c("", "NA", "-9999", "-9999.0"))
  }
  night <- read_site("_nightNEE.csv") %>%
    filter(is.finite(YEAR), is.finite(DOY), is.finite(TS), is.finite(NEE))
  if (!nrow(night)) stop("No usable nighttime respiration observations.")
  
  # Ten calendar years starting with the first year of usable nighttime flux.
  baseline_years <- seq.int(min(night$YEAR), length.out = 10L)
  ac <- read_site("_ac.csv") %>%
    filter(YEAR %in% baseline_years) %>%
    mutate(timestamp = as.POSIXct(
      sprintf("%04d-%02d-%02d %02d:%02d:00", YEAR, MONTH, DAY, HOUR, MINUTE),
      tz = "UTC"
    )) %>%
    filter(!is.na(timestamp)) %>%
    arrange(timestamp) %>%
    distinct(timestamp, .keep_all = TRUE)
  if (nrow(ac) < 2L) stop("Too few baseline temperature records.")
  seconds <- as.numeric(ac$timestamp)
  interval <- median(diff(seconds))
  if (!is.finite(interval) || interval <= 0) stop("Invalid sampling interval.")
  per_day <- as.integer(round(86400 / interval))
  if (per_day < 1L) stop("Invalid sampling interval.")
  
  annual_TS <- ac %>%
    group_by(YEAR) %>%
    summarise(annual_TS = mean(TS[is.finite(TS)]), .groups = "drop") %>%
    filter(is.finite(annual_TS)) %>%
    mutate(distance = abs(annual_TS - median(annual_TS)))
  
  # Previous 1- and 8-day TA means, excluding the current observation.
  # Skip lag windows that cross a gap in the timestamps.
  previous_TA <- function(n) {
    out <- rep(NA_real_, nrow(ac))
    if (n >= nrow(ac)) return(out)
    i <- seq.int(n + 1L, nrow(ac))
    ok <- is.finite(ac$TA)
    cs <- c(0, cumsum(ifelse(ok, ac$TA, 0)))
    count <- c(0, cumsum(ok))
    complete <- (seconds[i] - seconds[i - n] == n * interval) &
      (count[i] - count[i - n] == n)
    k <- i[complete]
    out[k] <- (cs[k] - cs[k - n]) / n
    out
  }
  ac$TA_1day <- previous_TA(per_day)
  ac$TA_8day <- previous_TA(8L * per_day)
  air_soil_data <- ac %>% filter(if_all(c(TS, TA, TA_1day, TA_8day), is.finite))
  if (nrow(air_soil_data) < 5L) stop("Insufficient paired air and soil temperatures.")
  air_soil <- stats::lm(TS ~ TA + TA_1day + TA_8day, data = air_soil_data)
  TS_TA <- sum(coef(air_soil)[c("TA", "TA_1day", "TA_8day")])
  if (!is.finite(TS_TA)) stop("Could not estimate the air-to-soil response.")
  delta_TA <- 10 * warming_rate
  delta_TS <- delta_TA * TS_TA
  
  gs <- feature_gs %>% filter(site_ID == site) %>% distinct(gStart, gEnd)
  if (nrow(gs) != 1L || !all(is.finite(unlist(gs))) || gs$gStart > gs$gEnd) {
    stop("Missing or ambiguous growing-season limits.")
  }
  profile <- ac %>%
    filter(!daytime, is.finite(TS), between(DOY, gs$gStart, gs$gEnd)) %>%
    group_by(DOY, HOUR, MINUTE) %>%
    summarise(TS_base = mean(TS), .groups = "drop") %>%
    filter(TS_base > 1) %>%
    mutate(TS_warm = TS_base + delta_TS,
           window_id = (DOY - gs$gStart) %/% 14L)
  if (!nrow(profile)) stop("No eligible growing-season nighttime TS profile.")
  night <- night %>% filter(YEAR %in% baseline_years, TS > 1)
  n_min <- if (site %in% c("US-ICt", "US-ICh", "US-ICs", "CH-Dav")) 90L else 200L
  windows <- split(seq_len(nrow(profile)), profile$window_id)
  window_starts <- gs$gStart + as.integer(names(windows)) * 14L
  window_ends <- pmin(window_starts + 13L, gs$gEnd)
  has_enough_NEE <- function(d) nrow(d) >= n_min && dplyr::n_distinct(d$TS) >= 3L
  
  # A reference year needs observed nighttime NEE for at least one window.
  # The widest allowed padding tests eligibility without fitting a curve.
  n_eligible_windows <- vapply(annual_TS$YEAR, function(year) {
    year_night <- night %>% filter(YEAR == year)
    sum(vapply(seq_along(windows), function(j) {
      d <- year_night %>% filter(between(DOY, window_starts[j] - 28L, window_ends[j] + 28L))
      has_enough_NEE(d)
    }, logical(1)))
  }, integer(1))
  eligible_years <- annual_TS %>%
    mutate(n_eligible_windows = n_eligible_windows) %>%
    filter(n_eligible_windows > 0L)
  if (!nrow(eligible_years)) {
    stop("No baseline year has enough observed nighttime NEE to fit a seasonal window.")
  }
  fit_years <- eligible_years %>%
    arrange(distance, YEAR) %>%
    slice_head(n = n_curve_years) %>%
    pull(YEAR)
  
  window_year_results <- bind_rows(lapply(fit_years, function(year) {
    year_night <- night %>% filter(YEAR == year)
    bind_rows(lapply(seq_along(windows), function(j) {
      rows <- windows[[j]]
      start <- window_starts[j]
      end <- window_ends[j]
      for (pad in seq.int(7L, 28L, by = 7L)) {
        d <- year_night %>% filter(between(DOY, start - pad, end + pad))
        if (has_enough_NEE(d)) break
      }
      n <- length(rows)
      result <- tibble(
        site_ID = site, reference_year = year, window_start = start,
        window_end = end, nighttime_hours = n * interval / 3600,
        n_fit_records = nrow(d), ER_base = NA_real_, ER_warm = NA_real_,
        ER_ratio = NA_real_, fraction_outside_fit = NA_real_,
        status = "insufficient observations or TS variation"
      )
      if (!has_enough_NEE(d)) return(result)
      
      tryCatch({
        fit <- fit_warming_ER_curve(d)
        temperatures <- c(profile$TS_base[rows], profile$TS_warm[rows])
        pred <- stats::fitted(fit, newdata = data.frame(TS = temperatures))[, "Estimate"]
        if (length(pred) != 2L * n || any(!is.finite(pred))) {
          stop("Incomplete historical or warmed predictions.")
        }
        ER_base <- mean(pred[seq_len(n)])
        ER_warm <- mean(pred[n + seq_len(n)])
        if (ER_base <= 0 || ER_warm <= 0) stop("Nonpositive predicted ER.")
        ER_ratio <- ER_warm / ER_base
        if (!is.finite(ER_ratio) || ER_ratio <= 0) stop("Invalid respiration ratio.")
        bounds <- range(d$TS)
        result$ER_base <- ER_base
        result$ER_warm <- ER_warm
        result$ER_ratio <- ER_ratio
        result$fraction_outside_fit <- mean(
          !between(profile$TS_base[rows], bounds[1], bounds[2]) |
            !between(profile$TS_warm[rows], bounds[1], bounds[2])
        )
        result$status <- "ok"
        result
      }, error = function(e) {
        result$status <- conditionMessage(e)
        result
      })
    }))
  }))
  
  # Equal weight for the usable reference years within each window.
  window_results <- window_year_results %>%
    group_by(site_ID, window_start, window_end, nighttime_hours) %>%
    summarise(
      n_reference_years = sum(is.finite(ER_ratio)),
      mean_ER_ratio = if (n_reference_years > 0L) mean(ER_ratio, na.rm = TRUE) else NA_real_,
      mean_ER_historical = if (n_reference_years > 0L) mean(ER_base, na.rm = TRUE) else NA_real_,
      fraction_outside_fit = if (n_reference_years > 0L)
        mean(fraction_outside_fit, na.rm = TRUE) else NA_real_,
      .groups = "drop"
    ) %>%
    mutate(ER_weight = mean_ER_historical * nighttime_hours)
  
  # Across windows, weight by historical ER rate times nighttime duration.
  usable_windows <- window_results %>% filter(n_reference_years > 0L)
  n_skipped <- nrow(window_results) - nrow(usable_windows)
  mean_ratio <- ER_base <- ER_warm <- fraction_outside_fit <- NA_real_
  if (nrow(usable_windows)) {
    mean_ratio <- with(usable_windows, weighted.mean(mean_ER_ratio, ER_weight))
    ER_base <- with(usable_windows, weighted.mean(mean_ER_historical, nighttime_hours))
    # Implied warmed rate under the window-ratio averaging rule.
    ER_warm <- ER_base * mean_ratio
    fraction_outside_fit <- with(usable_windows,
                                 weighted.mean(fraction_outside_fit, nighttime_hours))
  }
  profile_coverage <- sum(usable_windows$nighttime_hours) / sum(window_results$nighttime_hours)
  status <- if (!nrow(usable_windows)) {
    "no usable seasonal windows"
  } else if (n_skipped > 0L) {
    "partial window coverage"
  } else {
    "ok"
  }
  
  # Descriptive reference-year ratios over each year's own usable windows.
  year_results <- window_year_results %>%
    group_by(site_ID, reference_year) %>%
    summarise(
      n_windows_eligible = sum(status != "insufficient observations or TS variation"),
      n_windows = sum(is.finite(ER_ratio)),
      ER_base = if (n_windows > 0L)
        weighted.mean(ER_base, nighttime_hours, na.rm = TRUE) else NA_real_,
      ER_warm = if (n_windows > 0L)
        weighted.mean(ER_warm, nighttime_hours, na.rm = TRUE) else NA_real_,
      ER_ratio = ER_warm / ER_base,
      individual_profile_coverage = sum(nighttime_hours[is.finite(fraction_outside_fit)]) /
        sum(nighttime_hours),
      fraction_outside_fit = if (n_windows > 0L)
        weighted.mean(fraction_outside_fit, nighttime_hours, na.rm = TRUE) else NA_real_,
      .groups = "drop"
    )
  
  tibble(
    site_ID = site, lnER_warming_10yr = log(mean_ratio), mean_ER_ratio = mean_ratio,
    baseline_start = first(baseline_years), baseline_end = last(baseline_years),
    n_baseline_TS_years = dplyr::n_distinct(ac$YEAR[is.finite(ac$TS) & !ac$daytime & !is.na(ac$daytime)]),
    curve_years = paste(fit_years, collapse = ", "),
    n_eligible_curve_years = nrow(eligible_years),
    delta_TA = delta_TA, delta_TS = delta_TS, TS_TA = TS_TA,
    ER_base = ER_base, ER_warm = ER_warm,
    n_windows_skipped = n_skipped, profile_coverage = profile_coverage,
    fraction_outside_fit = fraction_outside_fit,
    status = status, year_results = list(year_results),
    window_results = list(window_results), window_year_results = list(window_year_results)
  )
}

warming_ER_diagnostics <- bind_rows(lapply(seq_len(nrow(outcome_siteperiod)), function(i) {
  site <- outcome_siteperiod$site_ID[i]
  if (is.na(site)) return(NULL)
  message("Ten-year nighttime ER warming calculation: ", site)
  tryCatch(
    warming_ER_10yr(site, outcome_siteperiod$warming_rate[i]),
    error = function(e) {
      warning(site, ": ", conditionMessage(e), call. = FALSE)
      tibble(site_ID = site, lnER_warming_10yr = NA_real_,
             status = conditionMessage(e), year_results = list(tibble()),
             window_results = list(tibble()), window_year_results = list(tibble()))
    }
  )
}))
stopifnot(!anyDuplicated(warming_ER_diagnostics$site_ID))
warming_ER_yearly_ratios <- bind_rows(warming_ER_diagnostics$year_results)
warming_ER_window_summary <- bind_rows(warming_ER_diagnostics$window_results)
warming_ER_window_year_ratios <- bind_rows(warming_ER_diagnostics$window_year_results)
warming_ER_diagnostics <- select(warming_ER_diagnostics, -year_results,
                                 -window_results, -window_year_results)
outcome_siteperiod$lnER_warming_10yr <- warming_ER_diagnostics$lnER_warming_10yr[
  match(outcome_siteperiod$site_ID, warming_ER_diagnostics$site_ID)
]

# ---- End added block ----



# 3-year responses: mean: 1.024269; range: 0.9855286 1.0709691; 1.014956 1.024616 1.032292
# 1-year responses: mean: 1.029506; 1.017282 1.029989 1.038526
# 2 1-year responses: mean: 1.029026； 1.019225 1.033413 1.039217
quantile(exp(outcome_siteperiod$lnER_warming_10yr), prob = c(0.25, 0.5, 0.75), na.rm = T)

# What I expected is that lnRECO_lnRatio_trend is positive; yes, RECO / Ratio = 1.036496 per 1C TA increase. 
t.test(outcome_siteperiod$lnRECO_lnRatio_trend)
exp(mean(outcome_siteperiod$lnRECO_lnRatio_trend) / mean(outcome_siteperiod$warming_rate))    # this part is really small. 


t.test(outcome_siteperiod$lnRatio_lnGPP_trend)

t.test(outcome_siteperiod$lnRECO_lnGPP_trend)           # this is so closed = 0. 

t.test(outcome_siteperiod$lnRatio_lnGPP_TAS)          


# Q1: if we know TAS_yearly, and warming rate, can we project RECO trend?
summary(lm(lnRECO_trend ~ warming_rate, data = outcome_siteperiod))  # warming alone, R2 = 0.2245. 

# Here, if I use f_ratio, model performance will be better than using warming rates. 
summary(lm(lnRECO_trend ~ lnER_warming_10yr, data = outcome_siteperiod))  # this is not true. CH-Lae;   %>% filter(nyear >= 20)
summary(lm(lnRECO_trend ~ TAS_yearly + lnER_warming_10yr + 0, data = outcome_siteperiod))  # I think this make sense now; %>% filter(nyear >= 20) 
# 15-year: Multiple R-squared:  0.7545,	Adjusted R-squared:  0.7445

fit <- lm(lnRECO_trend ~ TAS_yearly + warming_rate + 0, data = outcome_siteperiod, na.action = na.exclude)
summary(fit)  # Multiple R-squared:  0.7336,	Adjusted R-squared:  0.7228; 
outcome_siteperiod$residual <- residuals(fit)
# therefore, using warming_rate or lnER_warming_10yr give the similar results. 


# Show the 5 rows farthest from their fitted values, in either direction
outcome_siteperiod %>%
  dplyr::slice_max(abs(residual), n = 5, na_rm = TRUE, with_ties = FALSE)
plot(outcome_siteperiod$lnRECO_trend, outcome_siteperiod$TAS_yearly)
# ER trend can be well projected if we know warming rates and how ER at reference temperature changed. 

# So, Q2: what determines TAS_yearly? substrate availability and TAS_tot
summary(lm(TAS_yearly ~ lnGPP_trend, data = outcome_siteperiod))
# GPP only: lnGPP_trend   0.772735   0.233148   3.314  0.00247 **

outcome_siteperiod <- outcome_siteperiod %>% mutate(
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
) %>% mutate(lnGPP_trend_1C = lnGPP_trend / warming_rate )

# 20 year: 28 sites. 
summary(lm(TAS_yearly ~ TAS_tot + Climate_class_new + lnGPP_trend + 0, data = outcome_siteperiod ))
# Both are significant. 

summary(lm(TAS_warming ~ TAS_tot + Climate_class_new + 0, data = outcome_siteperiod))


outcome_siteperiod %>%
  filter(!is.na(TAS_yearly), !is.na(Climate_class_new)) %>%
  ggplot(aes(x = TAS_tot, y = TAS_warming, color = Climate_class_new)) +
  geom_point() +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE) +
  facet_wrap(~ Climate_class_new, ncol = 3) +
  labs(x = "Total TAS", y = "TAS per degree of warming") +
  guides(color = "none") +
  theme_classic() 

# strong consistence betweenTAS_warming and TAS_tot within climates with more long-term sites: Continental and subtropical
summary(lm(TAS_warming ~ TAS_tot + lnGPP_trend_1C + 0, data = outcome_siteperiod %>% filter(Climate_class_new == "Continental")))
# TAS_tot          5.7592     1.1157   5.162 0.000236 ***
# lnGPP_trend_1C   0.3599     0.1135   3.172 0.008041 ** 

summary(lm(TAS_warming ~ TAS_tot + lnGPP_trend_1C + 0, data = outcome_siteperiod %>% filter(Climate_class_new == "Subtropical")))
# TAS_tot          5.7008     2.7051   2.107  0.05121 . 
# lnGPP_trend_1C   0.7496     0.2217   3.381  0.00381 **

summary(lm(TAS_warming ~ TAS_tot + lnGPP_trend_1C + Climate_class_new + 0, data = outcome_siteperiod))
# TAS_tot                            3.32394    0.97065   3.424  0.00141 ** 
# lnGPP_trend_1C                     0.71838    0.10691   6.719 4.11e-08 ***

summary(lm(lnRECO_trend ~ lnGPP_trend, data = outcome_siteperiod))  # RECO trend is strongly affected by GPP trend. 

write.csv(outcome_siteperiod, file.path("data", "outcome_siteperiod_longterm.csv"), row.names = FALSE)


##############################Below are only used for project historical RECO change##########################
outcome_siteperiod <- read.csv(file.path("data", "outcome_siteperiod_longterm.csv"))
outcome_siteperiod <- outcome_siteperiod %>% filter(nyear_TAS >= 20 & nyear_GPP >= 15) # & nyear_GPP >= 20


outcome_siteperiod$lnRECO_change <- outcome_siteperiod$lnRECO_trend * outcome_siteperiod$nyear_TAS
outcome_siteperiod$lnGPP_change <- outcome_siteperiod$lnGPP_trend * outcome_siteperiod$nyear_TAS
outcome_siteperiod$lnER_warming <- outcome_siteperiod$lnER_warming_10yr * outcome_siteperiod$nyear_TAS / 10.0
outcome_siteperiod$dT <- outcome_siteperiod$warming_rate * outcome_siteperiod$nyear_TAS
outcome_siteperiod$TAS_tot_warming <- outcome_siteperiod$TAS_tot * outcome_siteperiod$dT

outcome_siteperiod$lnRECO_change_remaining <- outcome_siteperiod$lnRECO_change - outcome_siteperiod$lnER_warming - outcome_siteperiod$TAS_tot_warming
fit_remaining <- lm(data = outcome_siteperiod, lnRECO_change_remaining ~ Climate_class_new:lnGPP_change + 0)
summary(fit_remaining)

# fit_remaining <- lm(data = outcome_siteperiod, lnRECO_change_remaining ~ lnGPP_change + lnNEE_change + 0)
# summary(fit_remaining)         # slope of GPP change 0.723, slope of NEE change: 0.693 

outcome_siteperiod$lnRECO_change_project <- outcome_siteperiod$lnER_warming + outcome_siteperiod$TAS_tot_warming + predict(fit_remaining, newdata = outcome_siteperiod)

plot(outcome_siteperiod$lnRECO_change, outcome_siteperiod$lnRECO_change_project)

##
outcome_siteperiod %>%
  filter(!is.na(TAS_yearly)) %>%
  ggplot(aes(x = lnRECO_change, y = lnRECO_change_project)) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "gray50") +
  geom_point(aes(color = Climate_class_new)) +
  stat_poly_line(formula = y ~ x + 0, color = "black") +
  stat_poly_eq(use_label("eq", "R2", "P"), formula = y ~ x + 0) +
  coord_equal()
## 20-year, at log-scale: R-squared:  0.72; slope is 0.72      # 28 sites

outcome_siteperiod$RECO_change <- exp(outcome_siteperiod$lnRECO_change) - 1
outcome_siteperiod$RECO_change_project <- exp(outcome_siteperiod$lnRECO_change_project) - 1
summary(lm(data = outcome_siteperiod, RECO_change_project ~ RECO_change + 0))

outcome_siteperiod %>%
  filter(!is.na(TAS_yearly)) %>%
  # filter(RECO_change < 0.5) %>%
  ggplot(aes(x = RECO_change, y = RECO_change_project)) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "gray50") +
  geom_point(aes(color = Climate_class_new)) +
  stat_poly_line(formula = y ~ x + 0, color = "black") +
  stat_poly_eq(use_label("eq", "R2", "P"), formula = y ~ x + 0) +
  coord_equal()
## 20-year, at general scale. R-squared:  0.79; slope is 0.74      # 28 sites


