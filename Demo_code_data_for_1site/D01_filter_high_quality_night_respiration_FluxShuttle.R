# Prepare US-Kon inputs using the current FLUXNET Shuttle screening.
# Run only when you provide the correct address for this site's raw data file: 
# AMF_US-Kon_FLUXNET_FLUXMET_HH_2004-2019_v1.3_r1.csv

# it takes 1 minute to run. 

suppressPackageStartupMessages({
  library(dplyr)
  library(lubridate)
})
# Run from the repository root. THERMAL_DEMO_DIR overrides the demo directory.
demo_dir <- Sys.getenv("THERMAL_DEMO_DIR", unset = "Demo_code_data_for_1site")
if (!dir.exists(demo_dir)) stop("Demo folder not found: ", demo_dir)
if (!interactive()) grDevices::pdf(NULL)
source(file.path(demo_dir, "00_functions.R"))


#############################Attention##########################################
# Set raw_csv to the path of your half-hourly FLUXNET Shuttle data file.
raw_csv <- file.path(
  "/Volumes", "WZZ_disk", "Thermal_Acclimation", "SiteData",
  "FLUXNET_Shuttle09102026", "unzip",
  "AMF_US-Kon_FLUXNET_FLUXMET_HH_2004-2019_v1.3_r1.csv"
)
########################End of Attention########################################

if (!file.exists(raw_csv)) {
  stop("Set raw_csv in this script to the local US-Kon half-hourly Shuttle CSV. File not found: ", raw_csv)
}
site_id <- "US-Kon"
site_info <- read.csv(file.path(demo_dir, "site_info.csv"))
stopifnot(nrow(site_info) == 1L, identical(site_info$site_ID, site_id),
          identical(site_info$source, "FLUXNET_Shuttle"))

# Read only the columns used by the US-Kon preparation.
required <- c("TIMESTAMP_START", "TA_F_MDS", "TA_F_MDS_QC", "TA_ERA",
              "TS_F_MDS_1", "TS_F_MDS_1_QC", "NIGHT", "SW_IN_F_MDS")
columns <- names(data.table::fread(raw_csv, nrows = 0))
nee_pair <- c("NEE_VUT_REF", "NEE_VUT_REF_QC")
if (!all(nee_pair %in% columns)) nee_pair <- c("NEE_CUT_REF", "NEE_CUT_REF_QC")
required <- c(required, nee_pair)
missing <- setdiff(required, columns)
if (length(missing)) stop("Missing Shuttle columns: ", paste(missing, collapse = ", "))
optional <- intersect(c("SWC_F_MDS_1", "GPP_DT_VUT_REF", "GPP_NT_VUT_REF"), columns)
a <- data.table::fread(raw_csv, select = c(required, optional),
                     na.strings = c("", "NA", "-9999", "-9999.0"), data.table = FALSE)
if (nrow(a) < 2L) stop("The Shuttle CSV has fewer than two records.")
a$NEE_VUT_REF <- a[[nee_pair[1L]]]
a$NEE_VUT_REF_QC <- a[[nee_pair[2L]]]
for (column in setdiff(c("SWC_F_MDS_1", "GPP_DT_VUT_REF", "GPP_NT_VUT_REF"), names(a))) {
  a[[column]] <- NA_real_
}

dt <- ymd_hm(a$TIMESTAMP_START[2]) - ymd_hm(a$TIMESTAMP_START[1])
a$TIMESTAMP  <- ymd_hm(a$TIMESTAMP_START) + dt / 2
a$YEAR  <- year(a$TIMESTAMP)
a$MONTH <- month(a$TIMESTAMP)
a$DAY   <- day(a$TIMESTAMP)
a$DOY   <- yday(a$TIMESTAMP)
a$HOUR  <- hour(a$TIMESTAMP)
a$MINUTE <- minute(a$TIMESTAMP)


# For US-Kon, fill non-measured or missing air temperature with ERA5.
replace_ta <- is.na(a$TA_F_MDS) | is.na(a$TA_F_MDS_QC) | a$TA_F_MDS_QC != 0
a$TA_F_MDS[replace_ta] <- a$TA_ERA[replace_ta]
if (site_id %in% ts_config$site) {
  a <- reconstruct_TS(a, site_id, ts_config)$data
}

a_measure_night_complete <- a %>% filter(!is.na(TS_F_MDS_1)) %>% filter(TS_F_MDS_1_QC %in% c(0, 1, 2)) %>% filter(NEE_VUT_REF_QC == 0) %>% filter(NIGHT == 1) %>% filter(NEE_VUT_REF > -5 & NEE_VUT_REF < 30) 

if (!nrow(a_measure_night_complete)) stop("No nighttime observations passed screening.")
yStart <- min(a_measure_night_complete$YEAR)
yEnd <- max(a_measure_night_complete$YEAR)
nee_daily <- a %>% group_by(DOY) %>%
  summarise(TS = mean(TS_F_MDS_1, na.rm = TRUE),
            TA = mean(TA_F_MDS, na.rm = TRUE), .groups = "drop")
season <- estimate_active_ER_period(a, site_id, "TA_F_MDS", "TS_F_MDS_1",
                                    min_observed_doy = 180L)
if (season$status != "ok") stop(season$reason)
gStart <- if (is.na(site_info$gStart)) season$gStart else site_info$gStart
gEnd <- if (is.na(site_info$gEnd)) season$gEnd else site_info$gEnd
daily_in_season <- filter(nee_daily, between(DOY, gStart, gEnd))
tsStart <- quantile(daily_in_season$TS, 0.025, na.rm = TRUE)
tsEnd <- quantile(daily_in_season$TS, 0.975, na.rm = TRUE)
taStart <- quantile(daily_in_season$TA, 0.025, na.rm = TRUE)
taEnd <- quantile(daily_in_season$TA, 0.975, na.rm = TRUE)
southern_hemisphere <- FALSE

gap_max_thresh <- (gEnd-gStart+1) * 0.5
#   gap_total_thresh <- 2/3
# } else {
#   gap_max_thresh <- max(31, (gEnd-gStart+1) * 0.25)
#   gap_total_thresh <- max(1/3, gap_max_thresh / (gEnd-gStart+1))
# }

gap_max_thresh <- (gEnd-gStart+1) * 0.5
gap_total_thresh <- 0.7


# find long gap years
# I need to check if this works for the southern hemisphere.
a_check_gaps <- a_measure_night_complete[, c("TIMESTAMP", "DOY")]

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
# bad_TS_years <- a_measure_night_complete %>% filter(between(TS_F_MDS_1, tStart, tEnd)) %>% 
#   arrange(YEAR, TS_F_MDS_1) %>% group_by(YEAR) %>%
#   mutate(gap = TS_F_MDS_1 - lag(TS_F_MDS_1)) %>%
#   summarise(max_gap = max(gap, na.rm = TRUE)) %>%
#   filter(max_gap > max(0.2 * (tEnd - tStart), 1.0)) %>% distinct(YEAR) %>% pull()
# if (length(bad_TS_years) >= 1) {
#   good_years <- setdiff(good_years, bad_TS_years)    
# }


# US-Kon has no project-specified disturbance-year exclusions.
if (!length(good_years)) stop("No years passed the growing-season coverage check.")
# select good_years based on growing year
a_measure_night_complete <- a_measure_night_complete  %>% 
  mutate(growing_year = case_when(DOY <= 366 ~ YEAR, 
                                  TRUE ~ YEAR - 1)) %>% 
  filter(growing_year %in% good_years)
# change column names
a_measure_night_complete$TA <- a_measure_night_complete$TA_F_MDS
a_measure_night_complete$TS <- a_measure_night_complete$TS_F_MDS_1
a_measure_night_complete$SWC <- a_measure_night_complete$SWC_F_MDS_1
a_measure_night_complete$NEE <- a_measure_night_complete$NEE_VUT_REF

a_measure_night_complete <- a_measure_night_complete %>% dplyr::select(c(YEAR, MONTH, DAY, DOY, HOUR, MINUTE, NEE, TA, TS, SWC))

# select useful column and year to output
ac <- a[, c("YEAR", "MONTH", "DAY", "DOY", "HOUR", "MINUTE")]
ac$NEE <- a$NEE_VUT_REF
ac$NEE_QC  <- a$NEE_VUT_REF_QC
ac$TA  <- a$TA_F_MDS
ac$TS  <- a$TS_F_MDS_1
ac$SWC <- a$SWC_F_MDS_1
ac$NEE_uStar_f <- a$NEE_VUT_REF
ac$daytime <- a$NIGHT!=1
ac$SW_IN <- a$SW_IN_F_MDS
ac$GPP_DT <- a$GPP_DT_VUT_REF
ac$GPP_NT <- a$GPP_NT_VUT_REF


feature_gs <- data.frame(site_ID = site_id, gStart = gStart, gEnd = gEnd,
  taStart = taStart, taEnd = taEnd, tsStart = tsStart, tsEnd = tsEnd,
  nyear = length(good_years))
write.csv(ac, file.path(demo_dir, "US-Kon_ac.csv"), row.names = FALSE)
write.csv(a_measure_night_complete, file.path(demo_dir, "US-Kon_nightNEE.csv"), row.names = FALSE)
write.csv(feature_gs, file.path(demo_dir, "growing_season_feature_Shuttle_1site.csv"),
          row.names = FALSE)
