# this script will take ~3 hours to finish. 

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

# add an option of using TA or TS
# (environment variable TAS_TEMP_VAR, default "TS")
temp_var <- Sys.getenv("TAS_TEMP_VAR", "TS")
stopifnot(temp_var %in% c("TS", "TA"))

outcome_siteyear <- read.csv(file.path("data", paste0(temp_var, "_outcome_siteyear_temp.csv")))
outcome <- read.csv(file.path("data", paste0(temp_var, "_outcome_temp.csv")))

# yearly GPP by GOSIF, using 3*3 pixels around each tower site. 
gosif_yearly <- read.csv(file.path("data", "GOSIF_annual_3x3_49sites.csv"))

outcome_siteperiod <- data.frame()

nyear_total = 15

#----------------------------
# obtain sites with significant warming trends and >= 15 measurements
warming_sites <- data.frame()
for (id in 1:nrow(site_info)) {
  name_site <- site_info$site_ID[id]
  print(name_site)
  #
  df_site_period_window <- outcome_siteyear %>% filter(site_ID == name_site)
  if (length(unique(df_site_period_window$growing_year)) < nyear_total) { next }
  #
  path <- file.path(dir_rawdata, "RespirationData", paste0(name_site, '_ac.csv'))
  if (file.exists(path)) {
    ac <- read.csv(file.path(dir_rawdata, "RespirationData", paste0(name_site, '_ac.csv')))
    a_measure_night_complete <- read.csv(file.path(dir_rawdata, "RespirationData", paste0(name_site, '_nightNEE.csv')))
  } else {
    next
  }
  #
  df_warming <- ac %>% filter(YEAR %in% unique(a_measure_night_complete$YEAR)) %>%
    group_by(YEAR) %>% summarise(TA = mean(TA, na.rm = T), TS = mean(TS, na.rm = T), .groups = 'drop')
  fit = summary(lm(TA ~ YEAR, data = df_warming))
  if ( fit$coefficients["YEAR", "Pr(>|t|)"] < 0.05 ) {
    warming_sites <- bind_rows(warming_sites, data.frame(site_ID = name_site, warming_rate_TA = fit$coefficients["YEAR", "Estimate"]))   
  } 
}

#----------------------------------------------------------------------------------------------------------------------
# get annual GPP and RECO for warming sites. 
# I should use GPP partitioned by daytime methods. 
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
  lapply(unique(warming_sites$site_ID), read_shuttle_annual)
) %>%
  combine_annual_flux_pair() %>%
  mutate(GPP_DT = if_else(dt_ok, GPP_DT, NA_real_)) %>%
  select(site_ID, YEAR, GPP, RECO, partition_method, NEE, GPP_DT)

previous_yearly <- read.csv(
  file.path(dir_rawdata, "a_YY_carbon_flux_all.csv"),
  na.strings = missing_values) %>%
  filter(site_ID %in% warming_sites$site_ID) %>%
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
  mutate(GPP_DT = if_else(dt_ok, GPP_DT, NA_real_)) %>%
  select(site_ID, YEAR, GPP, RECO, partition_method, NEE, GPP_DT)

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
    ),
    GPP_DT = coalesce(GPP_DT_shuttle, GPP_DT_previous),
    GPP_DT_source = case_when(
      is.finite(GPP_DT_shuttle) ~ "FLUXNET_Shuttle",
      is.finite(GPP_DT_previous) ~ "previous"
    )) %>%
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

for (id in 1:nrow(warming_sites)) {
  # 
  name_site <- warming_sites$site_ID[id]
  #
  path <- file.path(dir_rawdata, "RespirationData", paste0(name_site, '_nightNEE.csv'))
  if (file.exists(path)) {
    a_measure_night_complete <- read.csv(path)
    ac <- read.csv(file.path(dir_rawdata, "RespirationData", paste0(name_site, '_ac.csv')))
  }  
  
  df_site_period_window <- outcome_siteyear %>% filter(site_ID == name_site)

  plot <- df_site_period_window %>% 
    ggplot(aes(x = growing_year, y = lnRatio, col = window)) +
    geom_point() +
    #    geom_smooth(method = 'lm') +
    labs(title = paste0(name_site, "-period window method"), y = "log(ERref of each period / ERref at first period)")
  #
  print(plot)
  
  mod <- lmerTest::lmer(lnRatio ~ growing_year + (1|window), data=df_site_period_window)
  outcome_siteperiod[id, "site_ID"] <- name_site
  outcome_siteperiod[id, "Climate_class"] <- site_info$Climate_class[site_info$site_ID == name_site]
  outcome_siteperiod[id, "IGBP"] <- site_info$IGBP[site_info$site_ID == name_site]
  outcome_siteperiod[id, "nyear_TAS"] <- length(unique(df_site_period_window$growing_year))
  
  outcome_siteperiod[id, c("TAS_yearly", "TASp_yearly")] <- coef(summary(mod))["growing_year", c("Estimate", "Pr(>|t|)")]
  outcome_siteperiod[id, c("warming_rate_TA")] <- warming_sites$warming_rate_TA[id]
  
  years_TAS <- model.frame(mod)$growing_year
  gosif_site <- gosif_yearly %>% filter(site_ID == name_site, between(YEAR, min(years_TAS), max(years_TAS)), is.finite(SIF_3x3), SIF_3x3 > 0) %>%
    mutate(lnGOSIF = log(SIF_3x3 / median(SIF_3x3)))
  
  outcome_siteperiod[id, "nyear_GOSIF"] <- n_distinct(gosif_site$YEAR)
  outcome_siteperiod[id, c("lnGOSIF_trend", "lnGOSIF_trend_p")] <- cal_sens_slope(gosif_site$YEAR, gosif_site$lnGOSIF)
  
  #
  ggplot(data = df_warming, aes(x = YEAR, y = TA)) +
    geom_point() +
    geom_smooth(method = "lm") +
    labs(x = "Year", y = "Growing-season air temperature", title = name_site) +
    theme_classic()
  
  if (name_site %in% annual_flux_sites) {
    control_year <- outcome$control_year[match(name_site, outcome$site_ID)]
    #
    shuttle_yearly_site <- annual_flux_yearly %>% filter(site_ID == name_site) %>% filter(!is.na(GPP))
    
    if (name_site == "CA-Ca3") {
      # for this site, only using shuttle data, because the GPP in 2005 from Amerflux-base partition is very different from those partitioned by FLUXNET_shuttle
      shuttle_yearly_site <- shuttle_yearly_site %>% filter(flux_source == "FLUXNET_Shuttle")
    }
    
    # being specific about this site, because its default control year has extremely low GPP
    if (name_site == "US-NC2") {
      control_year <- shuttle_yearly_site$YEAR[which.min(abs(shuttle_yearly_site$GPP - median(shuttle_yearly_site$GPP, na.rm = TRUE)))]
    }
    outcome_siteperiod[id, "nyear_GPP"] <- n_distinct(shuttle_yearly_site$YEAR[is.finite(shuttle_yearly_site$GPP)])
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
    #
    outcome_siteperiod[id, c("TAS_tot")] <- outcome$TAS[outcome$site_ID == name_site]
    #
    outcome_siteperiod[id, c("lnGPP_trend", "lnGPP_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$lnGPP)
    #
    outcome_siteperiod[id, c("lnRECO_trend", "lnRECO_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$lnRECO)
    #
    outcome_siteperiod[id, c("lnNEE_trend", "lnNEE_trend_p")] <- cal_sens_slope(comparison$growing_year, comparison$lnNEE)
    
    # get GPP trend using GPP partitioned by daytime method only
    gpp_dt_site <- annual_flux_yearly %>% filter(site_ID == name_site, YEAR %in% growing_years_selected, is.finite(GPP_DT), GPP_DT > 0)
    
    # Apply the same data-source exception for CA-Ca3
    if (name_site == "CA-Ca3") {
      gpp_dt_site <- gpp_dt_site %>% filter(GPP_DT_source == "FLUXNET_Shuttle")
    }
    
    gpp_dt_site <- gpp_dt_site %>% mutate(lnGPP_DT = log(GPP_DT / median(GPP_DT)))
    
    outcome_siteperiod[id, "nyear_GPP_DT"] <- n_distinct(gpp_dt_site$YEAR)
    if (n_distinct(gpp_dt_site$YEAR) >= 10) {
      outcome_siteperiod[id, c("lnGPP_DT_trend", "lnGPP_DT_trend_p")] <- cal_sens_slope(gpp_dt_site$YEAR, gpp_dt_site$lnGPP_DT)
    }
    # please note that lnGPP_DT_trend and lnGPP_trend are largely consitent, except for the site US-Whs.
    # For US-Whs, the difference between combined and daytime-only GPP trends is mainly due to missing daytime GPP in 2009 and 2011, two exceptionally low-GPP years. Excluding the two years, lnGPP_DT_trend (−0.02942) and lnGPP_trend (−0.02912) are similar.  
  }
}


# ---- Added block: direct nighttime ER response to ten years of warming ----
# Move this entire block together. It uses the site's warming_rate calculated
# above and adds the log of the historical-ER-weighted window ratio.
n_curve_years <- 3L                   # Choose 1L, 2L, 3L

fit_warming_ER_curve <- function(d) {
  
  brms::brm(
    brms::bf(
      NEE ~ C0 * exp(alpha * temp + beta * temp^2),
      alpha + beta + C0 ~ 1, nl = TRUE
    ),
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
    read.csv(
      file.path(dir_rawdata, "RespirationData", paste0(site, suffix)),
      na.strings = c("", "NA", "-9999", "-9999.0")
    )
  }
  
  # Read observed nighttime NEE.
  night <- read_site("_nightNEE.csv") %>%
    mutate(temp = .data[[temp_var]]) %>%
    filter(
      is.finite(YEAR),
      is.finite(DOY),
      is.finite(temp),
      is.finite(NEE)
    )
  
  if (!nrow(night)) stop("No usable nighttime respiration observations.")
  
  # Ten calendar years starting with the first usable year.
  baseline_years <- seq.int(min(night$YEAR), length.out = 10L)
  
  ac <- read_site("_ac.csv") %>%
    filter(YEAR %in% baseline_years) %>%
    mutate(
      temp = .data[[temp_var]],
      timestamp = as.POSIXct(
        sprintf("%04d-%02d-%02d %02d:%02d:00",
                YEAR, MONTH, DAY, HOUR, MINUTE),
        tz = "UTC"
      )
    ) %>%
    filter(!is.na(timestamp)) %>%
    arrange(timestamp) %>%
    distinct(timestamp, .keep_all = TRUE)
  
  if (nrow(ac) < 2L) stop("Too few baseline temperature records.")
  
  seconds <- as.numeric(ac$timestamp)
  interval <- median(diff(seconds))
  
  if (!is.finite(interval) || interval <= 0) {
    stop("Invalid sampling interval.")
  }
  
  per_day <- as.integer(round(86400 / interval))
  
  if (per_day < 1L) stop("Invalid sampling interval.")
  
  # Rank reference years according to annual mean TA or TS.
  annual_temp <- ac %>%
    group_by(YEAR) %>%
    summarise(
      annual_temp = mean(temp, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(is.finite(annual_temp)) %>%
    mutate(
      distance = abs(annual_temp - median(annual_temp))
    )
  
  
  # ----------------------------------------------------------
  # Estimate soil temperature response to air temperature
  # Calculate TS_TA for both TA and TS options
  # ----------------------------------------------------------
  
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
  
  TS_TA <- NA_real_
  
  if (all(c("TA", "TS") %in% names(ac))) {
    
    ac$TA_1day <- previous_TA(per_day)
    ac$TA_8day <- previous_TA(8L * per_day)
    
    air_soil_data <- ac %>%
      filter(if_all(c(TS, TA, TA_1day, TA_8day), is.finite))
    
    if (nrow(air_soil_data) >= 5L) {
      
      TS_TA <- tryCatch({
        
        air_soil <- lm(
          TS ~ TA + TA_1day + TA_8day,
          data = air_soil_data
        )
        
        sum(coef(air_soil)[c("TA", "TA_1day", "TA_8day")])
        
      }, error = function(e) NA_real_)
    }
  }
  
  
  # ----------------------------------------------------------
  # Temperature increase caused by 10 years of warming
  # ----------------------------------------------------------
  
  delta_TA <- 10 * warming_rate
  delta_TS <- delta_TA * TS_TA
  
  if (temp_var == "TS" && !is.finite(TS_TA)) {
    stop("Could not estimate the air-to-soil temperature response.")
  }
  
  delta_temp <- if (temp_var == "TS") delta_TS else delta_TA
  
  
  # ----------------------------------------------------------
  # Historical and warmed nighttime temperature regimes
  # ----------------------------------------------------------
  
  gs <- feature_gs %>%
    filter(site_ID == site) %>%
    distinct(gStart, gEnd)
  
  if (nrow(gs) != 1L ||
      !all(is.finite(unlist(gs))) ||
      gs$gStart > gs$gEnd) {
    
    stop("Missing or ambiguous growing-season limits.")
  }
  
  profile <- ac %>%
    filter(
      !daytime,
      is.finite(temp),
      between(DOY, gs$gStart, gs$gEnd)
    ) %>%
    group_by(DOY, HOUR, MINUTE) %>%
    summarise(
      temp_base = mean(temp),
      .groups = "drop"
    ) %>%
    filter(temp_base > 1) %>%
    mutate(
      temp_warm = temp_base + delta_temp,
      window_id = (DOY - gs$gStart) %/% 14L
    )
  
  if (!nrow(profile)) {
    stop("No eligible growing-season nighttime temperature profile.")
  }
  
  night <- night %>%
    filter(
      YEAR %in% baseline_years,
      temp > 1
    )
  
  n_min <- if (site %in% c("US-ICt", "US-ICh", "US-ICs", "CH-Dav", "US-Uaf", "IT-Tor")) {
    90L
  } else {
    200L
  }
  
  windows <- split(seq_len(nrow(profile)), profile$window_id)
  
  window_starts <- gs$gStart + as.integer(names(windows)) * 14L
  window_ends <- pmin(window_starts + 13L, gs$gEnd)
  
  has_enough_NEE <- function(d) {
    nrow(d) >= n_min && n_distinct(d$temp) >= 3L
  }
  
  # ----------------------------------------------------------
  # Select reference years with sufficient nighttime NEE
  # ----------------------------------------------------------
  
  n_eligible_windows <- vapply(annual_temp$YEAR, function(year) {
    
    year_night <- night %>% filter(YEAR == year)
    
    sum(vapply(seq_along(windows), function(j) {
      
      d <- year_night %>%
        filter(
          between(
            DOY,
            window_starts[j] - 28L,
            window_ends[j] + 28L
          )
        )
      
      has_enough_NEE(d)
      
    }, logical(1)))
    
  }, integer(1))
  
  eligible_years <- annual_temp %>%
    mutate(n_eligible_windows = n_eligible_windows) %>%
    filter(n_eligible_windows > 0L)
  
  if (!nrow(eligible_years)) {
    stop("No baseline year has enough observed nighttime NEE.")
  }
  
  fit_years <- eligible_years %>%
    arrange(distance, YEAR) %>%
    slice_head(n = n_curve_years) %>%
    pull(YEAR)
  
  
  # ----------------------------------------------------------
  # Fit temperature-ER curves for each reference year and window
  # ----------------------------------------------------------
  
  window_year_results <- bind_rows(lapply(fit_years, function(year) {
    
    year_night <- night %>% filter(YEAR == year)
    
    bind_rows(lapply(seq_along(windows), function(j) {
      
      rows <- windows[[j]]
      start <- window_starts[j]
      end <- window_ends[j]
      
      for (pad in seq.int(7L, 28L, by = 7L)) {
        
        d <- year_night %>%
          filter(between(DOY, start - pad, end + pad))
        
        if (has_enough_NEE(d)) break
      }
      
      n <- length(rows)
      
      result <- tibble(
        site_ID = site,
        temp_var = temp_var,
        reference_year = year,
        window_start = start,
        window_end = end,
        nighttime_hours = n * interval / 3600,
        n_fit_records = nrow(d),
        ER_base = NA_real_,
        ER_warm = NA_real_,
        ER_ratio = NA_real_,
        fraction_outside_fit = NA_real_,
        status = "insufficient observations or temperature variation"
      )
      
      if (!has_enough_NEE(d)) return(result)
      
      tryCatch({
        
        fit <- fit_warming_ER_curve(d)
        
        temperatures <- c(
          profile$temp_base[rows],
          profile$temp_warm[rows]
        )
        
        # Calculate posterior mean predictions.
        pred <- colMeans(
          brms::posterior_epred(
            fit,
            newdata = data.frame(temp = temperatures)
          )
        )
        
        if (length(pred) != 2L * n || any(!is.finite(pred))) {
          stop("Incomplete historical or warmed predictions.")
        }
        
        ER_base <- mean(pred[seq_len(n)])
        ER_warm <- mean(pred[n + seq_len(n)])
        
        if (ER_base <= 0 || ER_warm <= 0) {
          stop("Nonpositive predicted ER.")
        }
        
        ER_ratio <- ER_warm / ER_base
        
        if (!is.finite(ER_ratio) || ER_ratio <= 0) {
          stop("Invalid respiration ratio.")
        }
        
        bounds <- range(d$temp)
        
        result$ER_base <- ER_base
        result$ER_warm <- ER_warm
        result$ER_ratio <- ER_ratio
        
        result$fraction_outside_fit <- mean(
          !between(profile$temp_base[rows], bounds[1], bounds[2]) |
            !between(profile$temp_warm[rows], bounds[1], bounds[2])
        )
        
        result$status <- "ok"
        
        result
        
      }, error = function(e) {
        
        result$status <- conditionMessage(e)
        
        result
      })
      
    }))
    
  }))
  
  
  # ----------------------------------------------------------
  # Average ER ratios across reference years within each window
  # ----------------------------------------------------------
  
  window_results <- window_year_results %>%
    group_by(
      site_ID, temp_var,
      window_start, window_end, nighttime_hours
    ) %>%
    summarise(
      
      n_reference_years = sum(is.finite(ER_ratio)),
      
      mean_ER_ratio = if (n_reference_years > 0L)
        mean(ER_ratio, na.rm = TRUE) else NA_real_,
      
      mean_ER_historical = if (n_reference_years > 0L)
        mean(ER_base, na.rm = TRUE) else NA_real_,
      
      fraction_outside_fit = if (n_reference_years > 0L)
        mean(fraction_outside_fit, na.rm = TRUE) else NA_real_,
      
      .groups = "drop"
    ) %>%
    mutate(
      ER_weight = mean_ER_historical * nighttime_hours
    )
  
  
  # ----------------------------------------------------------
  # Weighted average ER ratio across seasonal windows
  # ----------------------------------------------------------
  
  usable_windows <- window_results %>%
    filter(n_reference_years > 0L)
  
  n_skipped <- nrow(window_results) - nrow(usable_windows)
  
  mean_ratio <- ER_base <- ER_warm <- fraction_outside_fit <- NA_real_
  
  if (nrow(usable_windows)) {
    
    mean_ratio <- with(
      usable_windows,
      weighted.mean(mean_ER_ratio, ER_weight)
    )
    
    ER_base <- with(
      usable_windows,
      weighted.mean(mean_ER_historical, nighttime_hours)
    )
    
    ER_warm <- ER_base * mean_ratio
    
    fraction_outside_fit <- with(
      usable_windows,
      weighted.mean(fraction_outside_fit, nighttime_hours)
    )
  }
  
  profile_coverage <-
    sum(usable_windows$nighttime_hours) /
    sum(window_results$nighttime_hours)
  
  status <- if (!nrow(usable_windows)) {
    
    "no usable seasonal windows"
    
  } else if (n_skipped > 0L) {
    
    "partial window coverage"
    
  } else {
    
    "ok"
  }
  
  
  # ----------------------------------------------------------
  # Summary for each reference year
  # ----------------------------------------------------------
  
  year_results <- window_year_results %>%
    group_by(site_ID, temp_var, reference_year) %>%
    summarise(
      
      n_windows_eligible = sum(
        status != "insufficient observations or temperature variation"
      ),
      
      n_windows = sum(is.finite(ER_ratio)),
      
      ER_base = if (n_windows > 0L)
        weighted.mean(ER_base, nighttime_hours, na.rm = TRUE)
      else NA_real_,
      
      ER_warm = if (n_windows > 0L)
        weighted.mean(ER_warm, nighttime_hours, na.rm = TRUE)
      else NA_real_,
      
      ER_ratio = ER_warm / ER_base,
      
      individual_profile_coverage =
        sum(nighttime_hours[is.finite(fraction_outside_fit)]) /
        sum(nighttime_hours),
      
      fraction_outside_fit = if (n_windows > 0L)
        weighted.mean(
          fraction_outside_fit, nighttime_hours, na.rm = TRUE
        ) else NA_real_,
      
      .groups = "drop"
    )
  
  
  # ----------------------------------------------------------
  # Site-level results
  # ----------------------------------------------------------
  
  tibble(
    site_ID = site,
    temp_var = temp_var,
    
    lnER_warming_10yr = log(mean_ratio),
    mean_ER_ratio = mean_ratio,
    
    baseline_start = first(baseline_years),
    baseline_end = last(baseline_years),
    
    n_baseline_temp_years = n_distinct(
      ac$YEAR[is.finite(ac$temp) & !ac$daytime & !is.na(ac$daytime)]
    ),
    
    curve_years = paste(fit_years, collapse = ", "),
    n_eligible_curve_years = nrow(eligible_years),
    
    delta_TA = delta_TA,
    delta_TS = delta_TS,
    TS_TA = TS_TA,
    delta_temp = delta_temp,
    
    ER_base = ER_base,
    ER_warm = ER_warm,
    
    n_windows_skipped = n_skipped,
    profile_coverage = profile_coverage,
    fraction_outside_fit = fraction_outside_fit,
    
    status = status,
    year_results = list(year_results),
    window_results = list(window_results),
    window_year_results = list(window_year_results)
  )
}


# ----------------------------------------------------------
# Run the calculation for all study sites
# ----------------------------------------------------------

warming_ER_diagnostics <- bind_rows(
  lapply(seq_len(nrow(outcome_siteperiod)), function(i) {
    
    site <- outcome_siteperiod$site_ID[i]
    
    if (is.na(site)) return(NULL)
    
    message(
      "Ten-year nighttime ER warming calculation (",
      temp_var, "): ", site
    )
    
    tryCatch(
      
      warming_ER_10yr(
        site,
        outcome_siteperiod$warming_rate_TA[i]
      ),
      
      error = function(e) {
        
        warning(site, ": ", conditionMessage(e), call. = FALSE)
        
        tibble(
          site_ID = site,
          temp_var = temp_var,
          lnER_warming_10yr = NA_real_,
          TS_TA = NA_real_,
          status = conditionMessage(e),
          year_results = list(tibble()),
          window_results = list(tibble()),
          window_year_results = list(tibble())
        )
      }
    )
  })
)

stopifnot(!anyDuplicated(warming_ER_diagnostics$site_ID))


# Extract detailed diagnostic results.
warming_ER_yearly_ratios <-
  bind_rows(warming_ER_diagnostics$year_results)

warming_ER_window_summary <-
  bind_rows(warming_ER_diagnostics$window_results)

warming_ER_window_year_ratios <-
  bind_rows(warming_ER_diagnostics$window_year_results)

warming_ER_diagnostics <- warming_ER_diagnostics %>%
  select(-year_results, -window_results, -window_year_results)


# ----------------------------------------------------------
# Export ER warming response and TS_TA to outcome_siteperiod
# ----------------------------------------------------------

idx <- match(outcome_siteperiod$site_ID, warming_ER_diagnostics$site_ID)

outcome_siteperiod[["lnER_warming_10yr"]] <- warming_ER_diagnostics$lnER_warming_10yr[idx]
outcome_siteperiod$TS_TA <- warming_ER_diagnostics$TS_TA[idx]

if (temp_var == "TA") {
  outcome_siteperiod$TAS_warming <- outcome_siteperiod$TAS_yearly / outcome_siteperiod$warming_rate_TA
  outcome_siteperiod$TAS_tot_yearly <- outcome_siteperiod$TAS_tot * outcome_siteperiod$warming_rate_TA
} else if (temp_var == "TS") {
  outcome_siteperiod$TAS_warming <- outcome_siteperiod$TAS_yearly / (outcome_siteperiod$warming_rate_TA * outcome_siteperiod$TS_TA)
  outcome_siteperiod$TAS_tot_yearly <- outcome_siteperiod$TAS_tot * outcome_siteperiod$warming_rate_TA * outcome_siteperiod$TS_TA
}

# ---- End added block ----


# 3-year responses: mean: 1.024269; range: 0.9855286 1.0709691; 1.011961 1.025023 1.036240
# 1-year responses: mean: 1.029506; 1.017282 1.029989 1.038526
# 2 1-year responses: mean: 1.029026； 1.019225 1.033413 1.039217
quantile(exp(outcome_siteperiod$lnER_warming_10yr), prob = c(0.25, 0.5, 0.75), na.rm = T)


# Q1: if we know TAS_yearly, and warming rate, can we project RECO trend?
summary(lm(lnRECO_trend ~ TAS_yearly + lnER_warming_10yr + 0, data = outcome_siteperiod))  # I think this make sense now; %>% filter(nyear >= 20) 
# 15-year: Multiple R-squared:  0.7399,	Adjusted R-squared:  0.7289

fit <- lm(lnRECO_trend ~ TAS_yearly + warming_rate_TA + 0, data = outcome_siteperiod, na.action = na.exclude)
summary(fit)  # Multiple R-squared:  0.7232,	Adjusted R-squared:  0.7114; 

# outcome_siteperiod$residual <- residuals(fit)
# # therefore, using warming_rate or lnER_warming_10yr give the similar results. 
# 
# # Show the 5 rows farthest from their fitted values, in either direction
# outcome_siteperiod %>%
#   dplyr::slice_max(abs(residual), n = 5, na_rm = TRUE, with_ties = FALSE)
# plot(outcome_siteperiod$lnRECO_trend, outcome_siteperiod$TAS_yearly)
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
) 

if (temp_var == "TA") {
  outcome_siteperiod$lnGPP_trend_1C <- outcome_siteperiod$lnGPP_trend / outcome_siteperiod$warming_rate_TA
  outcome_siteperiod$lnGOSIF_trend_1C <- outcome_siteperiod$lnGOSIF_trend / outcome_siteperiod$warming_rate_TA
} else if (temp_var == "TS") {
  outcome_siteperiod$lnGPP_trend_1C <- outcome_siteperiod$lnGPP_trend / (outcome_siteperiod$warming_rate_TA * outcome_siteperiod$TS_TA)
  outcome_siteperiod$lnGOSIF_trend_1C <- outcome_siteperiod$lnGOSIF_trend / (outcome_siteperiod$warming_rate_TA * outcome_siteperiod$TS_TA)
}

# 15 year: 49 sites. 
summary(lm(TAS_yearly ~ TAS_tot + Climate_class_new + lnGPP_trend + 0, data = outcome_siteperiod ))
# Both are significant. 

# all at the yearly timescale
summary(lm(TAS_yearly ~ TAS_tot_yearly + Climate_class_new + lnGPP_trend + 0, data = outcome_siteperiod ))
# TAS_tot_yearly                     2.168392   0.747974   2.899  0.00599 **
# lnGPP_trend                        0.623480   0.115295   5.408    3e-06 ***

# the correlation between TAS_yearly and TAS_tot_yearly is robust to the use of average of DT and NT GPP, the DT GPP only, and the GOSIF GPP. 
summary(lm(TAS_yearly ~ TAS_tot_yearly + Climate_class_new + lnGPP_DT_trend + 0, data = outcome_siteperiod ))
# TAS_tot_yearly                     2.098922   0.791849   2.651  0.01155 **
# lnGPP_DT_trend                     0.557259   0.118871   4.688 3.34e-05 ***

summary(lm(TAS_warming ~ TAS_tot + Climate_class_new + 0, data = outcome_siteperiod))
# TAS_tot: 3.72600    1.50139   2.482   0.0172 *

outcome_siteperiod %>%
  filter(!is.na(TAS_yearly), !is.na(Climate_class_new)) %>%
  filter(Climate_class_new %in% c("Continental", "Subtropical")) %>% 
  ggplot(aes(x = TAS_tot, y = TAS_warming, color = Climate_class_new)) +
  geom_point() +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE) +
  facet_wrap(~ Climate_class_new, ncol = 3) +
  labs(x = "Total TAS", y = "TAS per degree of warming") +
  guides(color = "none") +
  theme_classic() 

# please note that: these results are obtained when temp_var == "TS", when using temp_var == "TA", the correlation is weaker, may be nonsignificant.
# this is another reason, why we recommend to use surface soil temperature. 
# strong consistence between TAS_warming and TAS_tot within climates with more long-term sites: Continental and subtropical
summary(lm(TAS_warming ~ TAS_tot + lnGPP_trend_1C + 0, data = outcome_siteperiod %>% filter(Climate_class_new == "Continental")))
# TAS_tot          7.5671     1.5990   4.732 0.000486 ***
# lnGPP_trend_1C   0.3387     0.1079   3.138 0.008566 **  

summary(lm(TAS_warming ~ TAS_tot + lnGPP_trend_1C + 0, data = outcome_siteperiod %>% filter(Climate_class_new == "Subtropical")))
# TAS_tot          8.4156     3.2272   2.608  0.01904 * 
# lnGPP_trend_1C   0.7183     0.2001   3.590  0.00245 **

summary(lm(TAS_warming ~ TAS_tot + lnGPP_trend_1C + Climate_class_new + 0, data = outcome_siteperiod))
# TAS_tot                            3.88032    1.16861   3.320  0.00189 ** 
# lnGPP_trend_1C                     0.58929    0.11064   5.326 3.91e-06 ***

summary(lm(TAS_warming ~ TAS_tot + lnGOSIF_trend_1C + Climate_class_new + 0, data = outcome_siteperiod))
# TAS_tot                            3.284480   1.468619   2.236   0.0308 *
# lnGOSIF_trend_1C                   0.601862   0.303650   1.982   0.0542 .

# after removing GPP's effect, what the remaining thermal responses to 1C warming, remain nonsignificant (mean = -0.04, p = 0.21). 
outcome_siteperiod %>% mutate(TAS_warming_remain = TAS_warming - lnGPP_trend_1C * 0.59) %>%
ggplot(aes(x = "", y = TAS_warming_remain)) +
  geom_boxplot() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    x = "Decadal ER response excluding GPP's effect",
    y = "Decadal ER response per degree warming minus effects of GPP change"
  ) +
  theme_classic()

summary(lm(lnRECO_trend ~ lnGPP_trend, data = outcome_siteperiod))  # RECO trend is strongly affected by GPP trend. 

write.csv(outcome_siteperiod, file.path("data", paste0(temp_var, "_outcome_siteperiod_longterm.csv")), row.names = FALSE)


##############################Below are only used for project historical RECO change##########################
outcome_siteperiod <- read.csv(file.path("data", paste0(temp_var, "_outcome_siteperiod_longterm.csv")))
# outcome_siteperiod <- outcome_siteperiod %>% filter(nyear_TAS >= 20 & nyear_GPP >= 15) # & nyear_GPP >= 20


outcome_siteperiod$lnRECO_change <- outcome_siteperiod$lnRECO_trend * outcome_siteperiod$nyear_TAS
outcome_siteperiod$lnGPP_change <- outcome_siteperiod$lnGPP_trend * outcome_siteperiod$nyear_TAS
outcome_siteperiod$lnER_warming <- outcome_siteperiod$lnER_warming_10yr * outcome_siteperiod$nyear_TAS / 10.0
outcome_siteperiod$dT <- outcome_siteperiod$warming_rate_TA * outcome_siteperiod$nyear_TAS
if (temp_var == "TS") { outcome_siteperiod$dT = outcome_siteperiod$dT * outcome_siteperiod$TS_TA }
outcome_siteperiod$TAS_tot_warming <- outcome_siteperiod$TAS_tot * outcome_siteperiod$dT

outcome_siteperiod$lnRECO_change_remaining <- outcome_siteperiod$lnRECO_change - outcome_siteperiod$lnER_warming - outcome_siteperiod$TAS_tot_warming
fit_remaining <- lm(data = outcome_siteperiod, lnRECO_change_remaining ~ lnGPP_change + 0)    # Climate_class_new + lnGPP_change
# while climate-specific slope of lnGPP_change improve model performance significantly, but just slightly improve cross-validation performance. 
summary(fit_remaining)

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

outcome_siteperiod$RECO_change <- exp(outcome_siteperiod$lnRECO_change) - 1
outcome_siteperiod$RECO_change_project <- exp(outcome_siteperiod$lnRECO_change_project) - 1
summary(lm(data = outcome_siteperiod, RECO_change_project ~ RECO_change + 0))
# bias: 0.5%, very small. 
mean(outcome_siteperiod$RECO_change_project - outcome_siteperiod$RECO_change) / mean(abs(outcome_siteperiod$RECO_change)) 

outcome_siteperiod %>%
  filter(!is.na(TAS_yearly)) %>%
  # filter(RECO_change < 0.65) %>%
  ggplot(aes(x = RECO_change, y = RECO_change_project)) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "gray50") +
  geom_point(aes(color = Climate_class_new)) +
  stat_poly_line(formula = y ~ x + 0, color = "black") +
  stat_poly_eq(use_label("eq", "R2", "P"), formula = y ~ x + 0) +
  coord_equal()

# adding climate-specific slope improve by 10 %; R2 = 0.63
# using common slope, slope = 0.53, R2 = 0.51

# leave one site out analysis
# adding climate-specific slope: R2 = 0.51
# using common slope, slope = 0.53, R2 = 0.49

# Therefore, we eventually decided to use common slope. 

#------------------------------------------------------------------------------
# Test different model performance using Leave-one-site-out cross-validation
# Use the same valid 48 sites for all four models
# 1. Define the four models and perform cross-validation
dat <- outcome_siteperiod %>%
  filter(
    is.finite(lnRECO_change),
    is.finite(lnGPP_change),
    is.finite(lnER_warming),
    is.finite(TAS_tot_warming)
  )

stopifnot(!anyDuplicated(dat$site_ID))

n <- nrow(dat)

model_names <- c(
  "Biweekly warming\neffect",
  "GPP alone",
  "GPP + biweekly\nwarming effect",
  "GPP + biweekly warming\neffect + TRS_tot"
)

# Define the fixed contributions to log ER change in each model
offsets <- cbind(
  dat$lnER_warming,
  rep(0, n),
  dat$lnER_warming,
  dat$lnER_warming + dat$TAS_tot_warming
)

# Initialize predictions
ln_cv <- offsets

# Model 1 has only the fixed biweekly warming effect.
# Models 2–4 require estimation of the GPP coefficient.

for (j in 2:4) {
  
  dat_model <- dat
  
  # Remove the fixed contributions before estimating the GPP slope
  dat_model$remaining <- dat$lnRECO_change - offsets[, j]
  
  for (i in seq_len(n)) {
    
    # Fit the GPP slope using all sites except the validation site
    fit_cv <- lm(
      remaining ~ lnGPP_change + 0,
      data = dat_model[-i, ]
    )
    
    # Predict ER change at the excluded site
    ln_cv[i, j] <- offsets[i, j] +
      predict(fit_cv, newdata = dat_model[i, ])
  }
}

# Convert log changes to relative ER changes
observed <- exp( dat$lnRECO_change) - 1
projected_cv <- exp(ln_cv) - 1

#---------------------------------------
# 2. Calculate model performance
performance <- do.call(rbind, lapply(1:4, function(j) {
  pred <- projected_cv[, j]
  data.frame(
    model = model_names[j],
    
    # R-squared from regression through the origin
    R2 = summary(lm(pred ~ observed + 0))$r.squared,
    
    # # Predictive R-squared relative to the observed mean
    # predictive_R2 = 1 -
    #   sum((pred - observed)^2) /
    #   sum((observed - mean(observed))^2),
    
    # Root mean squared error (percentage points)
    RMSE = sqrt(mean((pred - observed)^2)) * 100,
    
    # Mean signed prediction error (percentage points)
    bias = mean(pred - observed) * 100
  )
}))

performance$model <- factor(performance$model, levels = model_names)
print(performance)

#-----------
# 3. Plot R², RMSE and mean prediction bias
# Common plotting function for the three performance metrics
plot_performance <- function(metric, ylab, digits = 2) {
  
  pdat <- performance
  pdat$value <- pdat[[metric]]
  
  ggplot(pdat, aes(x = model, y = value, fill = model)) +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_col(width = 0.65, color = "grey25") +
    geom_text(
      aes(
        label = sprintf(paste0("%.", digits, "f"), value),
        vjust = ifelse(value >= 0, -0.6, 1.4)
      ),
      size = 4
    ) +
    scale_fill_manual(values = c(
      "#9DA9B1", "#84B6C6", "#4E8A9D", "#18566B"
    )) +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
    labs(
      x = NULL,
      y = ylab,
      subtitle = paste0(
        "Leave-one-site-out cross-validation (n = ", n, ")"
      )
    ) +
    theme_classic() +
    theme(legend.position = "none")
}

# Cross-validation R-squared
print(plot_performance("R2", expression("Cross-validation " * R^2), 3))

# RMSE
print(plot_performance("RMSE", "RMSE (percentage points)"))

# Mean prediction bias
print(plot_performance("bias", "Mean prediction bias (percentage points)"))
