# This script obtains environmental and biological conditions potentially affecting thermal response strength
# Authors: Junna Wang, October, 2025

# This script gets soil carbon, climate conditions, and spectral information (GPP, LAI, EVI, NDVI). 
# Spectral information is from NASA earth data. 
# Elevation of DE-SfS is from 5-m global elevation map and elevation of other sites are from PI.

# this script takes 5 mins to run. 

library(librarian)
shelf(dplyr, lubridate, ggpubr, ggplot2, zoo, terra, corrplot, mblm, boot, readxl)
rm(list=ls())

####################Attention: change this directory based on your own directory of raw data
# dir_rawdata <- '/Volumes/MaloneLab/Research/Stability_Project/Thermal_Acclimation'
# (or set the environment variable TAS_DIR_RAWDATA)
dir_rawdata <- Sys.getenv("TAS_DIR_RAWDATA", '/Volumes/WZZ_disk/Thermal_Acclimation')
####################End Attention

# add an option of using TA or TS
# (environment variable TAS_TEMP_VAR, default "TS")
temp_var <- Sys.getenv("TAS_TEMP_VAR", "TS")
stopifnot(temp_var %in% c("TS", "TA"))

site_info <- read.csv(file.path('data', 'site_info.csv'))

files_FLUXNET_Shuttle  <- list.files(path=file.path(dir_rawdata, 'SiteData', 'FLUXNET_Shuttle09102026', "unzip"), pattern = "_FLUXNET_ERA5_YY_", full.names = TRUE)
ERA_TA <- read.csv(file.path("data", "era5_annual_TA_non_shuttle_2000_2025.csv"))

#--------------------------------------------SOIL DATA-------------------------------------
# get measured soil carbon data from AmeriFlux BIF data
BIF <- read.csv(file.path(dir_rawdata, 'AMF_AA-Net_BIF_CCBY4_20251017.csv'))
BIF.site <- BIF %>% filter(SITE_ID %in% site_info$site_ID) %>% filter(VARIABLE=='SOIL_CHEM_C_ORG') %>% group_by(SITE_ID) %>% summarise(soc_obs = mean(as.numeric(DATAVALUE), na.rm=T), .groups = 'drop')     # 26 sites
# the unit of SOIL_CHEM_C_ORG: g C kg soil-1

# more measured SOC data of top 30cm.
soc_concentration <- read_excel(file.path(dir_rawdata, "Measured_SOC_review.xlsx"), sheet = "SOC concentration")

# Depth-weighted mean SOC concentration between 0 and 30 cm
mean_soc_concentration_0_30 <- soc_concentration %>%
  filter(`Top (cm)` >= 0, `Bottom (cm)` <= 30) %>%
  mutate(thickness_cm = `Bottom (cm)` - `Top (cm)`) %>%
  group_by(site_ID) %>% summarise(soc_obs = mean(`Standardized SOC`, na.rm = TRUE), .groups = "drop") %>%
  rename("SITE_ID" = "site_ID") %>% filter(!SITE_ID %in% BIF.site$SITE_ID)

BIF.site <- rbind(BIF.site, mean_soc_concentration_0_30)


# if no measured data available, we use GSOCmap1.5.0.tif
# the unit of this product: total SOC stocks t/ha
stat.soil <- data.frame(site_ID=site_info$site_ID)
#
GSOCmap <- terra::rast(file.path(dir_rawdata, 'GSOCmap1.5.0.tif'))
# plot(GSOCmap)
#
xy <- data.frame(x=site_info$LONG, y=site_info$LAT)
# Extract SOC at exact site locations
stat.soil$GSOC <- terra::extract(GSOCmap, xy)[[2]]

#-------------
# Identify missing sites
missed <- which(is.na(stat.soil$GSOC))
xy.missed <- xy[missed, , drop = FALSE]

pt <- terra::vect(xy.missed, geom = c("x", "y"), crs = "EPSG:4326")
# Create a 1-km buffer around each tower
buffer <- terra::buffer(pt, width = 1000)

# Extract SOC stock values within each buffer
nearby <- terra::extract(GSOCmap, buffer, cells = TRUE)

# Remove NA values
nearby <- nearby %>% group_by(ID) %>% summarise(GSOC = mean(GSOCmap1.5.0, na.rm = T), .groups = "drop")

# Convert NaN to NA if all pixels are missing
nearby$GSOC[is.nan(nearby$GSOC)] <- NA_real_

# Match extracted values to missing sites by ID
stat.soil$GSOC[missed] <- nearby$GSOC[match(seq_along(missed), nearby$ID)]
#----------------

# Check how GSOC data are good
# Compare these field data with map data, why I did not think of this method? # 28 sites
tmp <- BIF.site %>% left_join(stat.soil, by=c('SITE_ID'='site_ID'))
cor.test(tmp$soc_obs, tmp$GSOC)  # p-value = 0.003585, r = 0.4123727
# plot(tmp$soc_obs, tmp$GSOC)


# I need to do some corrections for GSOC
model <- lm(data=tmp, GSOC ~ soc_obs)
BIF.site$GSOC_obs <- predict(model, tmp[c("soc_obs")])

stat.soil <- stat.soil %>% left_join(BIF.site, by=c('site_ID'='SITE_ID'))
stat.soil <- stat.soil %>% mutate(SOC = case_when(is.na(GSOC_obs) ~ GSOC,
                                                  !is.na(GSOC_obs) ~ GSOC_obs))

#---------------------------------------------------CLIMATE DATA---------------------------------
# calculate the following climatic variables
# mean annual NEE, mean annual GPP, and mean annual night NEE [I have to differentiate daytime and nighttime].
stat.climate <- data.frame(site_ID=character(), NEE=double(), NEE_day=double(), NEE_night=double(),                      
                           MATA=double(), SSTA=double(), IATA=double(), DRTA=double(), RSTA=double(),
                           MATS=double(), SSTS=double(), IATS=double(), DRTS=double(), RSTS=double(),
                           NEE2=double(), NEE_day2=double(), NEE_night2=double(), 
                           warm_rate=double(), warm_ratep=double())
# notation of variable names
# MA: mean annual; SS: seasonal variation; IA: inter-annual variation; RD: daily range; RS: seasonal range

# a function to calculate warming rate
mblm_slope_test <- function(x, y, R_boot = 1000, R_perm = 1000, seed = 123) {
  df <- data.frame(x = x, y = y)
  df <- df[complete.cases(df), ]
  
  set.seed(seed)
  
  slope <- unname(coef(mblm::mblm(y ~ x, data = df))[2])
  
  boot_fun <- function(d, i) {
    unname(coef(mblm::mblm(y ~ x, data = d[i, ]))[2])
  }
  
  b <- boot::boot(df, boot_fun, R = R_boot)
  ci <- boot::boot.ci(b, type = "perc")$percent[4:5]
  
  perm_slopes <- replicate(R_perm, {
    df_perm <- df
    df_perm$y <- sample(df_perm$y)
    unname(coef(mblm::mblm(y ~ x, data = df_perm))[2])
  })
  
  data.frame(
    slope = slope,
    ci_low = unname(ci[1]),
    ci_high = unname(ci[2]),
    p_perm = mean(abs(perm_slopes) >= abs(slope))
  )
}
#------------------
#
# Read ac data
files <- list.files(file.path(dir_rawdata, 'RespirationData'), pattern = '_ac.csv$', full.names = TRUE)
for (i in 1:length(files)) {
  # i = 67
  name_site <- substring(files[i], nchar(files[i])-12, nchar(files[i])-7)
  print(paste0(i, name_site))
  stat.climate[i, 1] <- name_site        # the last value
  ac <- read.csv(files[i])
  
  # use only the years with qualified data
  a_measure_night_complete <- read.csv(file.path(dir_rawdata, 'RespirationData', paste0(name_site, '_nightNEE.csv')))
  good_years <- sort(unique(a_measure_night_complete$YEAR))
  
  # I have to gap fill TA, TS, and NEE, if needed.
  if (!"TA_gf" %in% colnames(ac)) {
    T_gf <- ac %>% group_by(DOY, HOUR, MINUTE) %>% summarise(TA_gf=mean(TA, na.rm=T), TS_gf=mean(TS, na.rm=T), NEE_gf=mean(NEE_uStar_f, na.rm=T), .groups = 'drop')  # for gap fill only.    
    ac   <- ac %>% left_join(T_gf, by=c("DOY", "HOUR", "MINUTE"))
    #
    # I still need a standard gap-fill methods. 
    if (sum(is.na(ac$TA)) > 0) {
      ac$TA[is.na(ac$TA)] <- ac$TA_gf[is.na(ac$TA)]
    }
    if (sum(is.na(ac$TS)) > 0) {
      ac$TS[is.na(ac$TS)] <- ac$TS_gf[is.na(ac$TS)]
    }
    if (sum(is.na(ac$NEE_uStar_f)) > 0) {
      ac$NEE_uStar_f[is.na(ac$NEE_uStar_f)] <- ac$NEE_gf[is.na(ac$NEE_uStar_f)]
    } 
  }
  #
  # Do NEE separately
  # only use the selected years data; find good years from other datasets!
  # use interpolated values
  annual <- ac %>% filter(YEAR %in% good_years) %>% group_by(YEAR) %>% summarise(NEE=sum(NEE_uStar_f, na.rm=T), .groups = 'drop')
  annual_day   <- ac %>% filter(YEAR %in% good_years & daytime) %>% group_by(YEAR) %>% summarise(NEE=sum(NEE_uStar_f, na.rm=T), .groups = 'drop')
  annual_night <- ac %>% filter(YEAR %in% good_years & !daytime) %>% group_by(YEAR) %>% summarise(NEE=sum(NEE_uStar_f, na.rm=T), .groups = 'drop')
  # get time interval
  # dt <- as.numeric(ac$TIMESTAMP[2] - ac$TIMESTAMP[1])     this is a wrong way!
  dt <- abs(ac$MINUTE[2] + ac$HOUR[2] * 60 - ac$MINUTE[1] - ac$HOUR[1] * 60)
  #  
  ######alternative methods
  stat.climate[i, 2] <- mean(annual$NEE) * dt * 60 / 1000000 * 12        ### g C / m2;
  stat.climate[i, 3] <- mean(annual_day$NEE) * dt * 60 / 1000000 * 12    ### g C / m2;
  stat.climate[i, 4] <- mean(annual_night$NEE) * dt * 60 / 1000000 * 12  ### g C / m2;
  #
  # I have to interpolate missing values
  data_yearly  <- ac %>% filter(YEAR %in% good_years) %>% group_by(DOY, HOUR, MINUTE, daytime) %>% summarise(NEE=mean(NEE_uStar_f, na.rm=T), .groups = 'drop')
  # remove duplicate rows
  data_yearly  <- data_yearly[!duplicated(data_yearly[,c('DOY', 'HOUR', 'MINUTE')]), ]
  #
  data_yearly$time <- data_yearly$DOY + data_yearly$HOUR / 24 + data_yearly$MINUTE / 60 / 24
  # re-order the data
  data_yearly <- data_yearly %>% arrange(time)
  # then linear interpolation
  data_yearly$NEE.appr <- na.approx(data_yearly$NEE, data_yearly$time, na.rm = FALSE)
  # dealing with missing head and end data
  num_min <- min(which(!is.na(data_yearly$NEE.appr)))
  num_max <- max(which(!is.na(data_yearly$NEE.appr)))
  if (num_min > 1) {
    data_yearly$NEE.appr[1:(num_min-1)] <- data_yearly$NEE.appr[num_min]
  }
  if (num_max < nrow(data_yearly)) {
    data_yearly$NEE.appr[(num_max+1):nrow(data_yearly)] <- data_yearly$NEE.appr[num_max]
  } 
  # then sum
  stat.climate[i, 15] <- sum(data_yearly$NEE.appr) * dt * 60 / 1000000 * 12  ### g CO2 / m2  
  stat.climate[i, 16] <- sum(data_yearly$NEE.appr[data_yearly$daytime], na.rm=T) * dt * 60 / 1000000 * 12   ### g CO2 / m2; na.rm for tundra sites
  stat.climate[i, 17] <- sum(data_yearly$NEE.appr[!data_yearly$daytime], na.rm=T) * dt * 60 / 1000000 * 12  ### g CO2 / m2
  ##############################air temperature and soil temperature############################
  data_yearly  <- ac %>% filter(YEAR %in% good_years) %>% group_by(DOY) %>% summarise(TS=mean(TS, na.rm=T), TA=mean(TA, na.rm=T), .groups = 'drop')
  # Mean annual
  stat.climate[i, 5] <- mean(data_yearly$TA)
  stat.climate[i, 10] <- mean(data_yearly$TS)
  #
  # Seasonal variations
  data_1day      <- ac %>% filter(YEAR %in% good_years) %>% group_by(YEAR, DOY) %>% summarise(TSrange=max(TS, na.rm=T)-min(TS, na.rm=T), TArange=max(TA, na.rm=T)-min(TA, na.rm=T), TS=mean(TS, na.rm=T), TA=mean(TA, na.rm=T), .groups = 'drop')
  data_1year_sd  <- data_1day %>% group_by(YEAR) %>% summarise(TS=sd(TS, na.rm=T), TA=sd(TA, na.rm=T), .groups = 'drop')
  stat.climate[i, 6]  <- mean(data_1year_sd$TA)
  stat.climate[i, 11] <- mean(data_1year_sd$TS)
  #
  # Inter-annual variations
  data_1year_mn  <- data_1day %>% group_by(YEAR) %>% summarise(TS=mean(TS, na.rm=T), TA=mean(TA, na.rm=T), .groups = 'drop')
  stat.climate[i, 7]  <- sd(data_1year_mn$TA)
  stat.climate[i, 12] <- sd(data_1year_mn$TS)
  # Daily range
  stat.climate[i, 8]   <- mean(data_1day$TArange)
  stat.climate[i, 13]  <- mean(data_1day$TSrange, na.rm=T)
  # Seasonal range
  data_1year_rg  <- data_1day %>% group_by(YEAR) %>% summarise(TS=max(TS, na.rm=T)-min(TS, na.rm=T), TA=max(TA, na.rm=T)-min(TA, na.rm=T), .groups = 'drop')
  stat.climate[i, 9]  <- mean(data_1year_rg$TA)
  stat.climate[i, 14] <- mean(data_1year_rg$TS)
  
  # Warming rates
  # data_annual  <- ac %>% group_by(YEAR) %>% summarise(TA=mean(TA, na.rm=T), TS=mean(TS, na.rm=T), .groups = 'drop')
  data_annual  <- ac %>% filter(YEAR %in% good_years) %>% group_by(YEAR) %>% summarise(TA=mean(TA, na.rm=T), TS=mean(TS, na.rm=T), .groups = 'drop')
  
  # Remove annual TA in 2002 at the site CA-Ojp, because of too short observations in that year.
  if (name_site == "CA-Ojp") { data_annual <- data_annual[data_annual$YEAR != 2002, ] }
  
  if (length(good_years) <= 15) {
    if ( site_info$source[site_info$site_ID == name_site] == "FLUXNET_Shuttle" ) { 
      file  <- files_FLUXNET_Shuttle[grepl(name_site, files_FLUXNET_Shuttle)]
      ERA_data <- read.csv(file)
    } else {
      ERA_data <- ERA_TA %>% filter(site_ID == name_site) %>% rename("TIMESTAMP" = "year", "TA_ERA" = "era5_annual_mean_air_temperature_C")
    }
    years <- sort(unique(ERA_data$TIMESTAMP))
    
    left_years  <- sort(unique(years[years < min(good_years)]), decreasing = TRUE)
    right_years <- sort(unique(years[years > max(good_years)]))
    
    years_used <- min(good_years):max(good_years)
    for (ii in seq_len(max(length(left_years), length(right_years)))) {
      if (length(years_used) >= 15L) break
      
      if (ii <= length(left_years)) {
        years_used <- c(years_used, left_years[ii])
      }
      
      if (length(years_used) < 15L && ii <= length(right_years)) {
        years_used <- c(years_used, right_years[ii])
      }
    }
    years_used <- sort(years_used)
    data_annual <- tibble(YEAR = years_used) %>%
      left_join(data_annual, by = "YEAR") %>%
      left_join(ERA_data[, c("TIMESTAMP", "TA_ERA")], by = c("YEAR"="TIMESTAMP")) %>%
      mutate(TA_source = if_else(is.na(TA), "TA_ERA", "AC"),
             TA = coalesce(TA, TA_ERA)) %>%
      select(-TA_ERA)    
  }

  # stat.climate[i, 18:19] <- mblm_slope_test(x = data_annual$YEAR, y = data_annual$TA)[c("slope", "p_perm")]
  # stat.climate[i, 22:23] <- c(sens.slope(data_annual$TA)$estimates, sens.slope(data_annual$TA)$p.value) 
  # we finally decided to use linear regression, because it is closest to sens' slope and take account of missing years.
  stat.climate[i, 18:19] <- summary(lm(data = data_annual, TA ~ YEAR))$coefficient[2, c(1, 4)]
  
  # US-BZo has only 8 years TA and it covers a sharp short-term TA drop. So, we used TA trends from nearby US-BZB of the same IGBP class. 
  # if (name_site == "US-BZo") { stat.climate[i, 18:19] =  stat.climate[stat.climate$site_ID == "US-BZB", 18:19]   }
}

# Aridity index
global_aridity_index <- terra::rast(file.path(dir_rawdata, 'Global_Aridity_Index.tif'))
stat.climate <- left_join(data.frame(site_ID = site_info$site_ID), stat.climate, by = "site_ID") %>%
  mutate(aridity = terra::extract(global_aridity_index, xy)[[2]] / 10000)       # unit conversion

# correlation of these climatic variables
cor(stat.climate[, c(2:14, 18, 20)])

#---------------------------------------------------SPECTRAL DATA------------------------------------------------
# Take a look at spectral data
file1    <- read.csv(file.path(dir_rawdata, 'towers-MOD13A2-061-results.csv'))  ##EVI and NDVI

# only use good quality data
file1$MOD13A2_061__1_km_16_days_EVI[!file1$MOD13A2_061__1_km_16_days_VI_Quality_MODLAND_Description %in% c("VI produced, good quality", "VI produced, but check other QA")]  <- NA
file1$MOD13A2_061__1_km_16_days_NDVI[!file1$MOD13A2_061__1_km_16_days_VI_Quality_MODLAND_Description %in% c("VI produced, good quality", "VI produced, but check other QA")]  <- NA
file1$Date <- as.Date(file1$Date, format = "%m/%d/%y")

# Alternative way to calculate annual average values
file1_interp <- file1 %>% mutate(month = month(Date)) %>% group_by(ID, month) %>% 
  summarise(NDVI = max(mean(MOD13A2_061__1_km_16_days_NDVI, na.rm=T), 0.0), n_NDVI = sum(!is.na(MOD13A2_061__1_km_16_days_NDVI)), 
            EVI = max(mean(MOD13A2_061__1_km_16_days_EVI, na.rm=T), 0.0), n_EVI = sum(!is.na(MOD13A2_061__1_km_16_days_EVI)), .groups = 'drop')
# interpolate months with missed values
file1_interp <- file1_interp %>% group_by(ID) %>% mutate(NDVI_interp = na.approx(NDVI, rule = 2), EVI_interp = na.approx(EVI, rule = 2))


# file1_interp <- data.frame()
# IDs <- unique(file1$ID)
# for (id in IDs) {
#   # print(id)
#   data.site <- file1 %>% filter(ID == id)
#   data.site$NDVI <- na.approx(data.site$MOD13A2_061__1_km_16_days_NDVI, data.site$Date, na.rm = FALSE)
#   data.site$EVI <- na.approx(data.site$MOD13A2_061__1_km_16_days_EVI, data.site$Date, na.rm = FALSE)
#   file1_interp <- rbind(file1_interp, data.site[, c('ID', 'Date', 'NDVI', 'EVI')])
#   #
#   # p <- ggplot(data = data.site, aes(x=Date, y=MOD13A2_061__1_km_16_days_NDVI)) +
#   #   geom_point() +
#   #   labs(title = id)
#   # plot(p)
# }

#######
file2    <- read.csv(file.path(dir_rawdata, 'towers-MOD15A2H-061-results.csv'))  ## Fpar and LAI

# remove low quality data
file2$MOD15A2H_061_Fpar_500m[file2$MOD15A2H_061_FparLai_QC_MODLAND_Description == "Other Quality (back-up algorithm or fill values)"] <- NA
file2$MOD15A2H_061_Lai_500m[file2$MOD15A2H_061_FparLai_QC_MODLAND_Description == "Other Quality (back-up algorithm or fill values)"] <- NA
file2$Date <- as.Date(file2$Date, format = "%m/%d/%y")

# Alternative way to calculate annual average values
file2_interp <- file2 %>% mutate(month = month(Date)) %>% group_by(ID, month) %>% 
  summarise(Fpar = max(mean(MOD15A2H_061_Fpar_500m, na.rm=T), 0.0), n_Fpar = sum(!is.na(MOD15A2H_061_Fpar_500m)), 
            Lai = max(mean(MOD15A2H_061_Lai_500m, na.rm=T), 0.0), n_Lai = sum(!is.na(MOD15A2H_061_Lai_500m)), .groups = 'drop')

# interpolate months with missed values
file2_interp <- file2_interp %>% group_by(ID) %>% mutate(Fpar_interp = na.approx(Fpar, rule = 2), Lai_interp = na.approx(Lai, rule = 2))

#####
file3  <- read.csv(file.path(dir_rawdata, 'towers-MYD17A2HGF-061-results.csv'))  ##GPP

# remove low quality data
file3$MYD17A2HGF_061_Gpp_500m[file3$MYD17A2HGF_061_Psn_QC_500m_MODLAND_Description == "Other quality (back-up algorithm or fill values)"] <- NA
file3$Date <- as.Date(file3$Date, format = "%m/%d/%y")

# Alternative way to calculate annual average values
file3_interp <- file3 %>% mutate(month = month(Date)) %>% group_by(ID, month) %>% 
  summarise(GPP = max(mean(MYD17A2HGF_061_Gpp_500m, na.rm=T), 0.0), n_GPP = sum(!is.na(MYD17A2HGF_061_Gpp_500m)), .groups = 'drop')

file3_interp <- file3_interp %>% group_by(ID) %>% mutate(GPP_interp = na.approx(GPP, rule = 2))

# site average data: vegetation index
VI <- file1_interp %>% group_by(ID) %>% summarise(EVI=mean(EVI_interp, na.rm=T), NDVI=mean(NDVI_interp, na.rm=T)) 
# LAI: unitless
LAI <- file2_interp %>% group_by(ID) %>% summarise(Fpar=mean(Fpar_interp, na.rm=T), LAI=mean(Lai_interp, na.rm=T)) 
# GPP: kgC/m2/8d -> convert to kgC/m2/year
GPP <- file3_interp %>% group_by(ID) %>% summarise(GPP=mean(GPP_interp, na.rm=T)/8*365.25) 
data.spectral <- VI %>% left_join(LAI, by='ID') %>% left_join(GPP, by="ID")
# site year average data

#### the correlations between GPP, LAI, EVI, and NDVI of these sites; need to take a look at this first!  
data.spectral.tower <- data.spectral %>% left_join(stat.climate, by=c("ID"="site_ID" ))
corrplot(cor(data.spectral.tower[, 2:9]),
         method = "number",
         sig.level = 0.05,
         type = "upper" # show only upper side
)
# LAI, GPP are strongly related to NEE_day; try to use this. 

#--------------------------------combine soil, climate, spectral, and thermal response strength data together-------------

data.TAS_tot <- read.csv(file.path('data', paste0(temp_var, '_outcome_temp.csv')))
data.TAS_tot <- data.TAS_tot %>% rename("TAS_tot" = "TAS", "TAS_totp" = "TASp")

data.TAS <- read.csv(file.path('data', paste0(temp_var, '_outcome_temp_water_gpp.csv')))


acclimation <- site_info[, 1:7] %>% left_join(stat.climate[, c(1:8, 18:20)], by = "site_ID") %>% 
  left_join(data.spectral[, c("ID", "EVI", "NDVI", "LAI", "GPP")], by=c("site_ID" = "ID")) %>% 
  left_join(stat.soil[, c('site_ID', 'SOC')], by = "site_ID") %>% 
  left_join(data.TAS_tot[, c('site_ID', 'TAS_tot', 'TAS_totp')], by = "site_ID") %>% 
  left_join(data.TAS[, c('site_ID', 'TAS', 'TASp')], by = "site_ID")

#--------------------------------
# output the data used for identify drivers of thermal acclimation
write.csv(acclimation, file=file.path('data', paste0(temp_var, '_acclimation_data.csv')), row.names = F)
