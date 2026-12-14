# Purpose of this script: prepare for data for fitting temperature-respiration curves for AmeriFlux sites. 
# Output of this script: two .csv files. One for filtered night NEE, and the other for gap-filled whole time-series.
# Author: Junna Wang
#  It will take ~35 min to finish running this script. 


library(librarian)
shelf(dplyr, lubridate, amerifluxr, suncalc, REddyProc, lutz, zoo)
rm(list=ls())

source(file.path("workflows", "00_functions.R"))
####################Attention: change this directory based on your own directory of raw data
# dir_rawdata <- '/Volumes/MaloneLab/Research/Stability_Project/Thermal_Acclimation'
# (or set the environment variable TAS_DIR_RAWDATA)
dir_rawdata <- Sys.getenv("TAS_DIR_RAWDATA", '/Volumes/WZZ_disk/Thermal_Acclimation')
# dir_rawdata <- '/Users/junnawang/YaleLab/data_server'
####################End Attention
shuttle_dir = file.path(dir_rawdata, 'SiteData', 'FLUXNET_Shuttle09102026', "unzip")

files_AmeriFlux_BASE <- list.files(file.path(dir_rawdata, "SiteData", "AmeriFlux_BASE"), pattern=".zip$", full.names = T)

site_info <- read.csv(file.path('data', 'site_info.csv'))

feature_gs <- data.frame(site_ID=character(), gStart=double(), gEnd=double(), taStart=double(), taEnd=double(), tsStart=double(), tsEnd=double(), nyear=integer())  # growing season feature

# process every site, or only the sites named (space-separated) by the environment variable
# TAS_SITES; the growing-season table written at the end then holds only those sites
tas_sites <- strsplit(Sys.getenv("TAS_SITES"), "[[:space:]]+")[[1]]
tas_sites <- tas_sites[nzchar(tas_sites)]
stopifnot(all(tas_sites %in% site_info$site_ID))
site_ids <- if (length(tas_sites)) which(site_info$site_ID %in% tas_sites) else 1:nrow(site_info)

# put a for loop here
for (id in site_ids) {
  # id = 116
  print(id)
  data_source <- site_info$source[id]
  # This script only works for FLUXNET products
  if (!data_source %in% c("AmeriFlux_BASE")) {
    next
  }
  
  name_site <- site_info$site_ID[id]
  print(name_site)

  # read data
  a <- amf_read_base(files_AmeriFlux_BASE[grepl(name_site, files_AmeriFlux_BASE)], parse_timestamp=TRUE, unzip = T)
  a[a==-9999] <- NA
  if (name_site == "US-Myb") {
    # use data from the second year, because lots of missing NEE in the first year. 
    a <- a[17521:245424, ]
    # combine TS data at two depth
    a$TS_2_1_1[is.na(a$TS_2_1_1)] <- a$TS_2_2_1[is.na(a$TS_2_1_1)] * 0.9324892 + 0.9077066
  }

  ######################################decide day or night for every TIMESTAMP#######################################
  # get site long and lat
  sites <- amf_site_info()
  long_site  <- sites$LOCATION_LONG[sites$SITE_ID==name_site]
  lat_site   <- sites$LOCATION_LAT[sites$SITE_ID==name_site]
  
  # get the exact time zone, not using daylight saving so choose a winter date
  tz <- tz_offset(as.Date("2000-01-01"), tz_lookup_coords(lat=lat_site, lon=long_site, method='accurate'))
  if (tz$utc_offset_h > 0) {
    tz_site  <- paste0('Etc/GMT-', tz$utc_offset_h)
  } else {
    tz_site  <- paste0('Etc/GMT+', -tz$utc_offset_h)
  }
  
  # get sunrise and sunset time
  sunrise_set <- getSunlightTimes(
    date = seq.Date(as.Date(a$TIMESTAMP[1]), as.Date(a$TIMESTAMP[nrow(a)]), by = 1),       # Date format: YYYY-MM-DD
    keep = c("sunrise", "sunset"),
    lat = lat_site,
    lon = long_site,
    tz  = tz_site
  )
  
  # Force the time zone to GMT in order to be consistent with the date format in AmeriFlux database
  # Find a day with estimated sunrise and sunset
  iday_sun <- which(!is.na(sunrise_set$sunrise))[1]
  # ensure each row represents the same date
  sunrise_set$sunrise <- as.POSIXct(as.character(sunrise_set$sunrise), tz='GMT') + difftime(sunrise_set$date[iday_sun], as_date(sunrise_set$sunset[iday_sun]))
  sunrise_set$sunset <- as.POSIXct(as.character(sunrise_set$sunset), tz='GMT') + difftime(sunrise_set$date[iday_sun], as_date(sunrise_set$sunset[iday_sun]))

  # if in southern Hemisphere, so we need to change DOY values
  if (site_info$LAT[id] < -10) {
    a$DOY[a$DOY < 183] <- a$DOY[a$DOY < 183] + 366
    southern_hemisphere = TRUE
  } else {
    southern_hemisphere = FALSE
  }
  
  # create ancillary df
  ac <- a[, 1:7]  
  ac$DATE <- as.Date(ac$TIMESTAMP) 
  ac <- ac %>% left_join(sunrise_set, by = c('DATE' = 'date'))
  
  # determine: day-time or night-time
  dt <- difftime(a$TIMESTAMP[2], a$TIMESTAMP[1], units = "hours")
  a$daytime <- a$TIMESTAMP + dt/2.0 >= ac$sunrise & a$TIMESTAMP - dt/2.0 <= ac$sunset
  
  # special cases: sites in Arctic do not have sunrise and sunset sometime of a year
  if (name_site %in% c('US-ICt', 'US-ICh', "US-ICs")) {
    a$daytime[is.na(a$daytime) & between(a$MONTH, 4, 8)] <- TRUE
    a$daytime[is.na(a$daytime) & !between(a$MONTH, 4, 8)] <- FALSE
  }
  
  # not necessary to do this for the two sites. 
  if (name_site == "US-CMW") {
    # only use data after 2000
    a <- a %>% filter (YEAR > 2000)
    ac <- ac %>% filter (YEAR > 2000)
  }
  if (name_site == "CA-Mer") {
    # only use data after 1999, the first two-year data have some problems. 
    a <- a %>% filter (YEAR > 1999)
    ac <- ac %>% filter (YEAR > 1999)
  }
  if (name_site == "US-Wrc") {
    # no USTAR record in 1998
    a <- a %>% filter (YEAR > 1998)
    ac <- ac %>% filter (YEAR > 1998)
  }  
  # the problem persistent, but now in Shuttle dataset. 
  if (name_site == "US-Jo2") {
    # TA data from 123453~124049 has problems use Tsonic data 
    a$TA[123453:124049] <- a$T_SONIC[123453:124049] * 1.0183316 - 0.9299
  }  
  
  # this is still needed. 
  if (name_site == "US-BZS") {
    # TA data in 2012-2014 is not accurate, so use nearby US-BZF's TA data.
    a_BZF <- amf_read_base(files_AmeriFlux_BASE[grepl('US-BZF', files_AmeriFlux_BASE)], parse_timestamp=TRUE, unzip = T)
    a_BZF[a_BZF==-9999] <- NA
    df <- data.frame(BZS = a$TA_PI_F[between(a$YEAR, 2016, 2019)], BZF = a_BZF$TA_PI_F[between(a_BZF$YEAR, 2016, 2019)])
    mod <- lm(data=df, BZS ~ BZF)
    a$TA_PI_F[between(a$YEAR, 2012, 2014)] <- predict(mod, newdata = data.frame(BZF = a_BZF$TA_PI_F[between(a_BZF$YEAR, 2012, 2014)]))
  } 
  ######################################decide which variables to use#######################################
  # modify the dataframe ac
  if ("DATE" %in% colnames(ac)) {
    ac = subset(ac, select=-c(DATE, lat, lon, sunrise, sunset))
  }
  
  if (name_site == 'US-Ha2') {
  # combine data from two locations
    a$FC_A_1_1 <- a$FC_1_1_1
    a$FC_A_1_1[is.na(a$FC_A_1_1)] <- a$FC_2_1_1[is.na(a$FC_A_1_1)]
    a$TA_A_1_1 <- a$TA_1_1_1
    a$TA_A_1_1[is.na(a$TA_A_1_1)] <- a$TA_2_1_1[is.na(a$TA_A_1_1)]
    a$PPFD_IN_A_1_1 <- a$PPFD_IN_1_1_1
    a$PPFD_IN_A_1_1[is.na(a$PPFD_IN_A_1_1)] <- a$PPFD_IN_2_1_1[is.na(a$PPFD_IN_A_1_1)]
    a$RH_A_1_1 <- a$RH_1_1_1
    a$RH_A_1_1[is.na(a$RH_A_1_1)] <- a$RH_2_1_1[is.na(a$RH_A_1_1)]
    a$USTAR_A_1_1 <- a$USTAR_1_1_1
    a$USTAR_A_1_1[is.na(a$USTAR_A_1_1)] <- a$USTAR_2_1_1[is.na(a$USTAR_A_1_1)]
  } 
  
  NEEvars <- trimws(unlist(strsplit(site_info$NEE[id], "\\+")))
  for (iNEEvar in 1:length(NEEvars)) {
    if (iNEEvar == 1) {
      ac$NEE <- a[, NEEvars[iNEEvar]]
    } else {
      ac$NEE <- ac$NEE + a[, NEEvars[iNEEvar]]
    }
  }
  
  if (site_info$FC[id] != "") {
    # remove the NEE data without FC measurements
    ac$NEE[is.na(a[, trimws(site_info$FC[id])])]  <- NA
  }
  
  # combine NEE time series and FC time series; because either one is incomplete
  if (name_site == "CA-Man") {
    ac$NEE[is.na(ac$NEE)] <- a$FC[is.na(ac$NEE)] + a$SC[is.na(ac$NEE)]
  }
  
  # air temperature
  if (site_info$TA[id] != "") {
    ac$TA  <- a[, trimws(site_info$TA[id])]
  }
  
  # soil temperature
  if (site_info$TS[id] != "") {
    ac$TS  <- a[, trimws(site_info$TS[id])]
  }
    
  # call unified function to calculate soil temperature
  if (name_site %in% no_TS_sites) {
    a$TA_F_MDS <- ac$TA    
    ts_result <- reconstruct_missing_TS(a = a, name_site = name_site, ts_config = ts_config, long_mean_days = 8, shuttle_dir = shuttle_dir)
    ac$TS <- ts_result$data$TS_F_MDS_1
    
  } else if (name_site %in% ts_config$site) {
    a$TA_F_MDS <- ac$TA
    a$TA_F_MDS_QC <- ifelse(is.numeric(a$TA_F_MDS), 0, NA)
    a$TS_F_MDS_1 <- ac$TS
    a$TS_F_MDS_1_QC <- ifelse(is.numeric(a$TS_F_MDS_1), 0, NA)
    ts_result <- reconstruct_TS(a=a, name_site=name_site, ts_config=ts_config, long_mean_days=8)
    ac$TS <- ts_result$data$TS_F_MDS_1
    # summary(ts_result$model)
  }
  
  # soil water SWC
  if (site_info$SWC_use[id] == 'YES') {
    ac$SWC <- a[, trimws(site_info$SWC[id])]
    # deal with special cases
    if (name_site == 'US-NR1') {
      # use PI gap-filled data
      ac$SWC[is.na(ac$SWC)] <- a$SWC_PI_1[is.na(ac$SWC)]
    } 
    # interpolate SWC data if necessary because TS sensor has different frequency with other data
    x <- ac$SWC
    rle_x <- rle(is.na(x))
    min_gap <- min(rle_x$lengths[rle_x$values == TRUE])
    print(paste0('minimum soil gaps: ', min_gap))
    if (min_gap <= 8) {
      # Perform interpolation on eligible gaps only
      ac$SWC <- na.approx(x, na.rm = FALSE, maxgap = 8)
    }
  } else {
    ac$SWC <- NA
  }
  
  # SW_IN
  ac$SW_IN  <- a[, trimws(site_info$SW_IN[id])]
  if (substr(site_info$SW_IN[id], 1, 4) == 'PPFD') {
    # convert PPFD to SW_IN
    ac$SW_IN  <- ac$SW_IN / 2.3
  }
  
  # Special cases: US-Jo2: interpolating SW_IN, otherwise ReddyProc does not work for years before 2013 because of no SW_IN data. 
  if (name_site == "US-Jo2") {
    ac$SW_IN[which(is.na(ac$SW_IN))] <- ac$SW_IN[which(is.na(ac$SW_IN)) + 365*48*4]
  } else if (name_site == 'US-KM4') {
    # use PI gap-filled data
    ac$SW_IN[is.na(ac$SW_IN)] <- a$SW_IN_PI_F[is.na(ac$SW_IN)]
  }
  
  # USTAR
  ac$USTAR  <- a[, trimws(site_info$USTAR[id])]
  
  # RH or VPD
  if (site_info$RH[id] != '') {
    ac$RH  <- a[, trimws(site_info$RH[id])]
    convert_RH_VPD <- TRUE
  } else {
    ac$VPD <- a[, trimws(site_info$VPD[id])]
    convert_RH_VPD <- FALSE
  }
  
  ac$daytime <- a$daytime
  
  ######################################plot and check selected variables###################################
  # plot(ac$NEE)
  # plot(ac$TA)
  # plot(ac$TS)
  # if (site_info$SWC_use[id] == 'YES') {
  #   plot(ac$SWC)
  # }
  # plot(ac$SW_IN)
  # plot(ac$USTAR)
  # if (convert_RH_VPD) {
  #   plot(ac$RH)
  # } else {
  #   plot(ac$VPD)
  # }
  
  ##########################################do Ustar filtering#############################################
  NEE_yearly <- ac %>% group_by(DOY) %>% summarise(NEE=mean(NEE, na.rm=T), TS=mean(TS, na.rm=T), TA=mean(TA, na.rm=T))
  NEE_yearly_night <- ac %>% filter(!daytime) %>% group_by(DOY) %>% summarise(NEE=mean(NEE, na.rm=T), TS=mean(TS, na.rm=T), TA=mean(TA, na.rm=T))

  # Estimate start and end date of the ER active period. 
  # Tropical sites, all year growing season; check if we need to add more sites. 
  if (abs(site_info$LAT[id]) < 23.5 || (site_info$Climate_class[id] %in% c("Af", "Am", "Aw", "As", "Cfa", "Cfb", "Cwa") && site_info$IGBP[id] == "EBF")) {
    gStart <- min(NEE_yearly_night$DOY, na.rm = T)
    gEnd <- max(NEE_yearly_night$DOY, na.rm = T)
  } else {
    ac_tmp <- ac
    ac_tmp$NIGHT <- !ac$daytime
    ac_tmp$NEE_VUT_REF <- ac$NEE
    ac_tmp$NEE_VUT_REF_QC <- as.numeric(is.na(ac$NEE))
    df_ER_period <- estimate_active_ER_period(a = ac_tmp, site_id = name_site, ta_var = "TA", ts_var = "TS", 
                                              southern_hemisphere = southern_hemisphere, threshold_fraction = 0.20,
                                              temp_threshold = 2, min_observed_doy = 180L)
    rm(ac_tmp)
    if (df_ER_period$status == "ok") {
      gStart <- df_ER_period$gStart
      gEnd   <- df_ER_period$gEnd
      if (df_ER_period$trimmed_days > 0) {
        print(paste0(name_site, " has trimmed days at boundaries ", df_ER_period$trimmed_days))
      }
    } else if (df_ER_period$status == "skipped") {
      # jump out of the loop
      next
    }
  }
  # if user inputs the start and end dates, using them.  
  if (!is.na(site_info$gStart[id])) {
    gStart <- as.numeric(site_info$gStart[id])
  }
  if (!is.na(site_info$gEnd[id])) {
    gEnd <- as.numeric(site_info$gEnd[id])
  }
  
  # temperature range of growing season
  tmp <- NEE_yearly %>% filter(between(DOY, gStart, gEnd))
  tsStart <- quantile(tmp$TS, c(0.025), na.rm=T)
  tsEnd   <- quantile(tmp$TS, c(0.975), na.rm=T)
  taStart <- quantile(tmp$TA, c(0.025), na.rm=T)
  taEnd   <- quantile(tmp$TA, c(0.975), na.rm=T)
  
  #
  # Create seasonStarts with two columns: one is day, and the other is year!
  years  <- unique(ac$YEAR)
  seasonStarts <- data.frame(DOY = rep(c(gStart, gEnd), length(years)), YEAR=rep(years, each=2))
  #
  # create the data frame
  ac_u       <- data.frame(DateTime = ymd_hm(a$TIMESTAMP_END))   # The first dataset has to be 00:30
  ac_u$NEE   <- ac$NEE
  ac_u$Rg    <- ac$SW_IN
  ac_u$Tair  <- ac$TA
  ac_u$Ustar <- ac$USTAR

  if (convert_RH_VPD) {
    ac_u$rH    <- ac$RH
    ac_u$VPD <- fCalcVPDfromRHandTair(ac_u$rH, ac_u$Tair)
  } else {
    ac_u$VPD <- ac$VPD
  }

  if (dt == 1) {
    EProc <- sEddyProc$new(name_site, ac_u, c('NEE', 'Rg', 'Tair', 'VPD', 'Ustar'), DTS.n=24)
  } else {
    EProc <- sEddyProc$new(name_site, ac_u, c('NEE', 'Rg', 'Tair', 'VPD', 'Ustar'))
  }
  # Rg should not have negative values.
  EProc$sSetLocationInfo(LatDeg = lat_site, LongDeg = long_site, TimeZoneHour = tz$utc_offset_h)
  #
  # estimated Ustar threshold is too small for this site, using yearly estimate
  if (name_site == "US-ChR") {
    # use default season, and yearly threshold
    uStarTh <- EProc$sEstUstarThold()
    
    EProc$sMDSGapFillAfterUstar('NEE', FillAll = FALSE, isVerbose = FALSE)
    ac$NEE_uStar_f <- EProc$sExportResults()$NEE_uStar_f
    #
    ac_u <- ac_u %>% mutate(seasonYear = year(DateTime)) %>% 
      left_join(uStarTh[uStarTh$aggregationMode == 'year', c(2, 4)], by="seasonYear")
  } else {
    ac_u$season <- usCreateSeasonFactorYdayYear(
      ac_u$DateTime - 15*60, starts = seasonStarts)  # it sets back 15 min.
    #
    uStarTh <- EProc$sEstUstarThold(seasonFactor = ac_u$season)
    
    # gap fill NEE, air temperature and soil temperature
    # By default the gap-filling uses annually aggregated estimates of uStar-Threshold.
    # we can also use a different threshold for each of the defined seasons, by calling the two functions
    # EProc$useSeaonsalUStarThresholds()
    # EProc$sGetUstarScenarios()
    # I only want annually aggregated estimated, because some sites have no seasonal estimates
    EProc$sMDSGapFillAfterUstar('NEE', FillAll = FALSE, isVerbose = FALSE)
    ac$NEE_uStar_f <- EProc$sExportResults()$NEE_uStar_f
    #
    ac_u <- ac_u %>% left_join(uStarTh[,3:4], by="season")
  }
  ac$uStarTh <- ac_u$uStar  
  
  #
  #########################################end with Ustar filtering#######################################
  if (site_info$SWC_use[id] == 'YES') {
    a_measure     <- ac %>% filter(!is.na(NEE) & !is.na(TS) & !is.na(SWC) & !is.na(USTAR)) %>% filter(USTAR >= uStarTh)
  } else {
    a_measure     <- ac %>% filter(!is.na(NEE) & !is.na(TS) & !is.na(USTAR)) %>% filter(USTAR >= uStarTh)
  }
  #
  if (name_site %in% c("US-ICh", "US-ICt", "US-ICs")) {
    # tundra sites take advantage of data with little light
    a_measure_night_complete <- a_measure %>% filter(SW_IN < 10 | !daytime) %>% filter(NEE > -5 & NEE < 30)
  } else {
    a_measure_night_complete <- a_measure %>% filter(!daytime) %>% filter(NEE > -5 & NEE < 30)
  }
  
  #
  for (i in years) {
    a_measure_night_year <- a_measure_night_complete %>% filter(YEAR==i)
    # check length of gaps and do a distribution
    if (nrow(a_measure_night_year) > 1) {
      gap <- as.integer(a_measure_night_year$TIMESTAMP[2:nrow(a_measure_night_year)] - a_measure_night_year$TIMESTAMP[1:(nrow(a_measure_night_year)-1)])
      plot(a_measure_night_year$TS, a_measure_night_year$NEE, main=as.character(i), xlim=c(-10, 40), ylim=c(-10, 40))      # TA_1_1_1
      # check air temperature and soil temperature relationship
      plot(a_measure_night_year$TA, a_measure_night_year$TS, main=as.character(i), xlim=c(-10, 40), ylim=c(-5, 40))
      # see gaps each year
      plot(a_measure_night_year$TIMESTAMP, a_measure_night_year$NEE, main=as.character(i), xlim=c(as.POSIXct(paste0(i, "-01-01 00:00:00")), as.POSIXct(paste0(i, "-12-31 00:00:00"))))
    } else {
      print(i)
    }
  }

  # save site-specific TS~NEE curve
  # png(paste0("graphs/", name_site, "TS_NEEnight_relation.png"), width = 1200, height = 1200)
  # par(mfrow = c(2, 2))
  # plot(a_measure_night_complete$TS, a_measure_night_complete$NEE, main=name_site)
  # plot(NEE_yearly$DOY, NEE_yearly$NEE)
  # plot(NEE_yearly$DOY, NEE_yearly$TS)
  # plot(NEE_yearly_night$DOY, NEE_yearly_night$NEE)
  # dev.off()
  
  #########################################remove years with big gaps#######################################
  # # max gap and total large gap threshold
  # if (name_site %in% c("US-ICt", "US-ICh", "US-ICs", "BR-Ma2", "BR-Sa1")) {
  #   # use larger gap threshold because lack of data at these Tundra and tropical sites. 
  #   gap_max_thresh <- 60
  #   gap_total_thresh <- 0.8
  # } else {
  #   gap_max_thresh <- max(31, (gEnd-gStart+1) * 0.225)
  #   gap_total_thresh <- max(1/3, gap_max_thresh / (gEnd-gStart+1))
  # }
  
  gap_max_thresh <- (gEnd-gStart+1) * 0.5
  gap_total_thresh <- 0.7

  # find long gap years
  a_check_gaps <- a_measure_night_complete[, c("TIMESTAMP", "DOY")]
  yStart <- a_measure_night_complete$YEAR[1]
  yEnd   <- a_measure_night_complete$YEAR[nrow(a_measure_night_complete)]

  # adding the start and end of growing season date
  if (southern_hemisphere) {
    gStart_original <- ifelse(gStart > 366, gStart-366, gStart)
    gEnd_original <- ifelse(gEnd > 366, gEnd-366, gEnd)
    a_gs_dates <- data.frame(TIMESTAMP = c(as.POSIXct((gStart_original - 1) * 86400 + as.numeric(dt/2, units = "secs"), origin = paste0(yStart:yEnd, "-01-01"), tz = "UTC"), 
                                           as.POSIXct((gEnd_original - 1) * 86400 + as.numeric(dt/2, units = "secs"), origin = paste0(yStart:yEnd, "-01-01"), tz = "UTC")), 
                             DOY = c(rep(gStart, yEnd - yStart + 1), rep(gEnd, yEnd - yStart + 1)))
  } else {
    a_gs_dates <- data.frame(TIMESTAMP = c(as.POSIXct((gStart - 1) * 86400 + as.numeric(dt/2, units = "secs"), origin = paste0(yStart:yEnd, "-01-01"), tz = "UTC"), 
                                           as.POSIXct((gEnd - 1) * 86400 + as.numeric(dt/2, units = "secs"), origin = paste0(yStart:yEnd, "-01-01"), tz = "UTC")), 
                             DOY = c(rep(gStart, yEnd - yStart + 1), rep(gEnd, yEnd - yStart + 1)))
  } 
  a_check_gaps <- a_check_gaps %>% rbind(a_gs_dates) %>% unique %>% arrange(TIMESTAMP)

  good_years <- a_check_gaps %>%
    mutate(growing_year = case_when(DOY <= 366 ~ year(TIMESTAMP),
                                    TRUE ~ year(TIMESTAMP) - 1)) %>%
    arrange(growing_year, TIMESTAMP) %>%  # <-- Sort before lag
    group_by(growing_year) %>%
    filter(DOY >= gStart & DOY <= gEnd) %>%
    mutate(lag_date = dplyr::lag(TIMESTAMP)) %>%
    mutate(gap = as.numeric(difftime(TIMESTAMP, lag_date, units = "days"))) %>%
    mutate(gap_large = ifelse(gap > 14, gap, 0)) %>%
    filter(!is.na(gap)) %>%
    summarise(gap_max = max(gap, na.rm=T), gap_total = sum(gap_large, na.rm=T) / (gEnd - gStart + 1)) %>%
    filter(gap_max < gap_max_thresh &  gap_total < gap_total_thresh) %>%
    distinct(growing_year) %>% pull()

  # # ensure every degree of TS have measurements
  # bad_TS_years <- a_measure_night_complete %>% filter(between(TS, tStart, tEnd)) %>%
  #   arrange(YEAR, TS) %>% group_by(YEAR) %>%
  #   mutate(gap = TS - lag(TS)) %>%
  #   summarise(max_gap = max(gap, na.rm = TRUE)) %>%
  #   filter(max_gap > max(0.2 * (tEnd - tStart), 1.0)) %>% distinct(YEAR) %>% pull()
  # if (length(bad_TS_years) >= 1) {
  #   good_years <- setdiff(good_years, bad_TS_years)
  # }

  years2remove_automation <- setdiff(ac$YEAR[1]:ac$YEAR[nrow(ac)], good_years)
  
  # years to remove due to PI reported disturbances and bad data quality
  year_str <- site_info$year_removed[id]
  year_parts <- strsplit(year_str, ",")[[1]]
  years2remove <- unlist(lapply(year_parts, function(part) {
    if (grepl(":", part)) {
      rng <- as.numeric(strsplit(part, ":")[[1]])
      seq(rng[1], rng[2])
    } else {
      as.numeric(part)
    }
  }))
  
  if (length(years2remove) >= 1) {
    good_years <- setdiff(good_years, years2remove)
  }

  ############################prepare to output two datasets: a_measure_night_complete and ac#######################################
  #
  a_measure_night_complete <- a_measure_night_complete %>% 
    filter(YEAR %in% good_years) %>%
    dplyr::select(c(YEAR, MONTH, DAY, DOY, HOUR, MINUTE, NEE, TA, TS, SWC))

  iStart = a_measure_night_complete$YEAR[1]
  iEnd   = a_measure_night_complete$YEAR[nrow(a_measure_night_complete)]
  ac <- ac %>% filter(between(YEAR, iStart, iEnd)) %>% dplyr::select(c(YEAR, MONTH, DAY, DOY, HOUR, MINUTE, NEE_uStar_f, TA, TS, SWC, SW_IN, daytime))

  # I have to gap fill TA, TS, NEE;
  T_gf <- ac %>% group_by(DOY, HOUR, MINUTE) %>% summarise(TA_gf=mean(TA, na.rm=T), TS_gf=mean(TS, na.rm=T), NEE_gf=mean(NEE_uStar_f, na.rm=T))  # for gap fill only.
  # ensure no NA values
  for (i in 4:6) {
    na.gf <- which(is.na(T_gf[,i]))
    for (j in na.gf) {
      T_gf[j, i] <- T_gf[max(j - 24/as.numeric(dt), 1), i]
    }
  }
  
  if (!"TA_gf" %in% colnames(ac)) {
    ac   <- ac %>% left_join(T_gf, by=c("DOY", "HOUR", "MINUTE"))
  }

  if (sum(is.na(ac$TA)) > 0) {
    ac$TA[is.na(ac$TA)] <- ac$TA_gf[is.na(ac$TA)]
  }
  if (sum(is.na(ac$TS)) > 0) {
    ac$TS[is.na(ac$TS)] <- ac$TS_gf[is.na(ac$TS)]
  }
  if (sum(is.na(ac$NEE_uStar_f)) > 0) {
    ac$NEE_uStar_f[is.na(ac$NEE_uStar_f)] <- ac$NEE_gf[is.na(ac$NEE_uStar_f)]
  }

  
  # save the ac and a_measure_night_complete data:
  write.csv(ac, file=file.path(dir_rawdata, "RespirationData", paste0(name_site, '_ac.csv')), row.names = F)
  write.csv(a_measure_night_complete, file=file.path(dir_rawdata, "RespirationData", paste0(name_site, '_nightNEE.csv')), row.names = F)

  feature_gs <- bind_rows(feature_gs, data.frame(site_ID=name_site, gStart=gStart, gEnd=gEnd, taStart=taStart, taEnd=taEnd, tsStart=tsStart, tsEnd=tsEnd, nyear=length(good_years)))
}

# output growing season features
write.csv(feature_gs, file=file.path('data', 'growing_season_feature_AmeriFlux.csv'), row.names = F)
