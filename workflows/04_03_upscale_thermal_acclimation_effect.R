# This script estimates the effect of thermal acclimation on future ecosystem respiration at global scale
# Authors: Junna Wang, Dec. 2026

# It takes ~3 mins to finish. 

library(librarian)
shelf(dplyr, tidyr, lubridate, ggpubr, ggplot2, ggsignif, cowplot, terra)
rm(list=ls())

####################Attention: change this directory based on your own directory of raw data
# dir_rawdata <- '/Volumes/MaloneLab/Research/Stability_Project/Thermal_Acclimation'
# (or set the environment variable TAS_DIR_RAWDATA)
dir_rawdata <- Sys.getenv("TAS_DIR_RAWDATA", '/Volumes/WZZ_disk/Thermal_Acclimation')
####################End Attention
#

options(na.action = na.omit)
data.future <- read.csv(file.path('data', 'acclimation_data_future_ssp245.csv'))

summary(lm(data = data.future, TAS_tot ~ IGBP))
summary(lm(data = data.future, TAS_tot ~ Climate_class))
summary(lm(data = data.future, TAS_tot ~ Climate_class + IGBP))

# Pool tropical evergreen broadleaf forests, savannas, and woody savannas.
# Apply the same grouping to tower sites and mapped respiration weights.
pool_tropical_vegetation <- function(climate, vegetation) {
  if_else(climate %in% "Tropical" & vegetation %in% c("EBF", "SAV_WSA"),
          "EBF_SAV_WSA", vegetation)
}

data <- data.future %>%
  mutate(
    Climate_class_new = case_when(
      Climate_class %in% c("BSk", "BSh", "BWk", "BWh") ~ "Arid & semi-arid",
      Climate_class %in% c("Am", "Af", "Aw") ~ "Tropical",
      Climate_class %in% c("Dfa", "Dfb", "Dwa", "Dwb", "Dsa", "Dfc", "Dfd", "Dwc", "Cfa", "Cfb", "Cfc", "Cwa", "Csb", "Csa") ~ "Temperate",
      Climate_class == "ET" ~ "Polar",
      TRUE ~ as.character(Climate_class)
    )
  ) %>%
  mutate(IGBP_new = case_when(IGBP %in% c("CSH") ~ 'CSH', IGBP %in% c("DBF") ~ 'DBF', IGBP %in% c("EBF") ~ 'EBF',
                              IGBP %in% c("ENF") ~ 'ENF', IGBP %in% c("GRA") ~ 'GRA', IGBP %in% c("MF") ~ 'MF',
                              IGBP %in% c("SAV", "WSA") ~ 'SAV_WSA', IGBP %in% c("WET") ~ 'WET', IGBP %in% c("OSH") ~ 'OSH', 
                              IGBP %in% c("DNF") ~ 'DNF')) %>%
  mutate(IGBP_new = pool_tropical_vegetation(Climate_class_new, IGBP_new))

summary(lm(data = data, TAS_tot ~ Climate_class_new))

# Analyze the realistic cases
data <- data %>% mutate(NEE_night_mod_f = RECO_change_longterm, 
                        NEE_night_mod_fa = RECO_change_longterm_a)

# add one more column
data$NEE_night_mod_fa50 <- data$NEE_night_mod_fa
# add one column indicating significance
data$sig <- data$TAS_totp < 0.05


# ###do a correction to future respiration, assuming no overcompensation
# threshold <- pmin(data$NEE_night_mod_p, data$NEE_night_mod_f)
# data$NEE_night_mod_fa[data$NEE_night_mod_fa < threshold]     <- threshold[data$NEE_night_mod_fa < threshold]
# data$NEE_night_mod_fa50[data$NEE_night_mod_fa50 < threshold] <- threshold[data$NEE_night_mod_fa50 < threshold]

# find the sites with significant thermal acclimation
data$NEE_night_mod_fa50[!data$sig] <- data$NEE_night_mod_f[!data$sig]

# get fractions
data$f_ratio    <- data$NEE_night_mod_f      # / data$NEE_night_mod_p
data$fa_ratio   <- data$NEE_night_mod_fa     # / data$NEE_night_mod_p
data$fa50_ratio <- data$NEE_night_mod_fa50   # / data$NEE_night_mod_p

#
data_climate <- data %>% group_by(Climate_class_new) %>% 
  summarise(TAS_tot_mean = mean(TAS_tot, na.rm = T), TAS_tot_sd_climate = sd(TAS_tot, na.rm = T),
            f_ratio_mean = mean(f_ratio, na.rm = T), f_ratio_sd_climate = sd(f_ratio, na.rm = T),
            fa50_ratio_mean = mean(fa50_ratio, na.rm = T), fa50_ratio_sd_climate = sd(fa50_ratio, na.rm = T),
            acclim_ratio_mean = mean(fa50_ratio - f_ratio, na.rm = T))

data_climate_igbp <- data %>% group_by(Climate_class_new, IGBP_new) %>% 
  summarise(n = sum(!is.na(TAS_tot)), TAS_tot_mean = mean(TAS_tot, na.rm = T), TAS_tot_sd = sd(TAS_tot, na.rm = T),
            f_ratio_mean = mean(f_ratio, na.rm = T), f_ratio_sd = sd(f_ratio, na.rm = T),
            fa50_ratio_mean = mean(fa50_ratio, na.rm = T), fa50_ratio_sd = sd(fa50_ratio, na.rm = T),
            acclim_ratio_mean = mean(fa50_ratio - f_ratio, na.rm = T)) 

#
data_climate_igbp <- data_climate_igbp %>%
  ungroup() %>%
  left_join(
    data_climate %>%
      ungroup() %>%
      select(Climate_class_new, TAS_tot_sd_climate, f_ratio_sd_climate, fa50_ratio_sd_climate),
    by = "Climate_class_new"
  ) %>%
  mutate(
    TAS_tot_sd    = if_else(n < 4, TAS_tot_sd_climate, TAS_tot_sd),
    f_ratio_sd    = if_else(n < 4, f_ratio_sd_climate, f_ratio_sd),
    fa50_ratio_sd = if_else(n < 4, fa50_ratio_sd_climate, fa50_ratio_sd)
  ) %>%
  select(-ends_with("_sd_climate"))

# calculate standard errors
data_climate_igbp <- data_climate_igbp %>% mutate(TAS_tot_se = TAS_tot_sd / sqrt(n), f_ratio_se = f_ratio_sd / sqrt(n), 
                                                  fa50_ratio_se = fa50_ratio_sd / sqrt(n))

#--------------------------------------------------------------------------------------
# get global climate map
climate <- terra::rast(file.path(dir_rawdata, "koppen_geiger_0p00833333.tif"))
igbp <- terra::rast(file.path(dir_rawdata, "968_Land_Cover_Class_0.25degree.nc"), subds = "land_cover_class")
stopifnot(terra::nlyr(igbp) == 1L)

#
nee <- terra::rast(file.path('data', 'NEE_annual_2012_2021.tif'))
gpp <- terra::rast(file.path('data', 'GPP_annual_2012_2021.tif'))


# Climate codes 1–3 = A, 4–7 = B, 8–28 = C/D, and 29–30 = E.
climate_names <- c("Tropical", "Arid & semi-arid", "Temperate", "Polar")
climate_groups <- rep(seq_along(climate_names), c(3, 4, 21, 2))
igbp_names <- c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH",
                "SAV_WSA", "GRA", "WET")
# Codes 8 and 9 both map to SAV_WSA. Other land-cover types are outside
# the supplied site-based IGBP scheme.
igbp_groups <- c(NA_integer_, 1:7, 8L, 8L, 9L, 10L, rep(NA_integer_, 6L))
ratios <- c(nrow(climate) / nrow(igbp), ncol(climate) / ncol(igbp))
stopifnot(all(ratios == 30))
ratio <- 30L

cover <- as.integer(values(igbp))
cover[!cover %in% 0:17] <- NA_integer_
land <- igbp_groups[cover + 1L]
ter <- as.vector(values(nee + gpp))


# A longitude strip one fine cell wide gives the area for each latitude row.
e <- ext(climate)
strip <- rast(nrows = nrow(climate), ncols = 1,
              xmin = xmin(e), xmax = xmin(e) + res(climate)[1],
              ymin = ymin(e), ymax = ymax(e), crs = crs(climate))
row_area <- as.vector(values(cellSize(strip, unit = "m")))

groups <- expand.grid(Climate_class_new = climate_names, IGBP_new = igbp_names,
                      stringsAsFactors = FALSE)
totals <- matrix(0, nrow(groups), 3,
                 dimnames = list(NULL, c("mapped_m2", "valid_m2", "TER_g_C_yr")))
readStart(climate)
for (row in seq_len(nrow(igbp))) {
  coarse_cells <- (row - 1L) * ncol(igbp) + seq_len(ncol(igbp))
  if (!any(!is.na(land[coarse_cells]))) next
  fine_rows <- (row - 1L) * ratio + seq_len(ratio)
  codes <- as.integer(readValues(climate, row = fine_rows[1], nrows = ratio))
  codes[!codes %in% 1:30] <- NA_integer_
  climate_id <- climate_groups[codes]
  land_id <- rep(rep(land[coarse_cells], each = ratio), times = ratio)
  keep <- !is.na(climate_id) & !is.na(land_id)
  if (!any(keep)) next
  
  key <- climate_id[keep] + length(climate_names) * (land_id[keep] - 1L)
  area <- rep(row_area[fine_rows], each = ncol(climate))[keep]
  flux <- rep(rep(ter[coarse_cells], each = ratio), times = ratio)[keep]
  valid <- is.finite(flux)
  flux[!valid] <- 0
  band <- rowsum(cbind(area, area * valid, area * flux), key)
  bins <- as.integer(rownames(band))
  totals[bins, ] <- totals[bins, , drop = FALSE] + band
}
readStop(climate)

groups <- groups %>%
  mutate(
    IGBP_new = pool_tropical_vegetation(Climate_class_new, IGBP_new),
    mapped_area_km2 = totals[, "mapped_m2"] / 1e6,
    valid_TER_area_km2 = totals[, "valid_m2"] / 1e6,
    TER_Pg_C_yr = totals[, "TER_g_C_yr"] / 1e15
  ) %>%
  summarise(
    mapped_area_km2 = sum(mapped_area_km2),
    valid_TER_area_km2 = sum(valid_TER_area_km2),
    TER_Pg_C_yr = if (valid_TER_area_km2 > 0) sum(TER_Pg_C_yr) else NA_real_,
    .by = c(Climate_class_new, IGBP_new)
  ) %>%
  arrange(match(Climate_class_new, climate_names), match(IGBP_new, igbp_names)) %>%
  group_by(Climate_class_new) %>%
  mutate(
    TER_pct_within_climate =
      100 * TER_Pg_C_yr / sum(TER_Pg_C_yr, na.rm = TRUE)
  ) %>%
  ungroup()


data_climate_igbp <- data_climate_igbp %>% left_join(groups[, c("Climate_class_new", "IGBP_new", "TER_Pg_C_yr", "TER_pct_within_climate")], 
                                                     by = c("Climate_class_new", "IGBP_new"))

# data_climate_igbp <- data_climate_igbp %>% filter(!Climate_class_new %in% c("Tropical", "Polar"))
#
sum((data_climate_igbp$f_ratio_mean - 1) * data_climate_igbp$TER_Pg_C_yr) / sum(data_climate_igbp$TER_Pg_C_yr)
sum(data_climate_igbp$f_ratio_se * data_climate_igbp$TER_Pg_C_yr) / sum(data_climate_igbp$TER_Pg_C_yr)
# realistic substrate increase: 0.1145399 +/- 0.01905045

sum((data_climate_igbp$fa50_ratio_mean - 1) * data_climate_igbp$TER_Pg_C_yr) / sum(data_climate_igbp$TER_Pg_C_yr)
sum(data_climate_igbp$fa50_ratio_se * data_climate_igbp$TER_Pg_C_yr) / sum(data_climate_igbp$TER_Pg_C_yr)
# realistic substrate increase: 0.1017032 +/- 0.0270793

w <- data_climate_igbp$TER_Pg_C_yr
D <- sum(w * (data_climate_igbp$f_ratio_mean - 1))
R <- sum(data_climate_igbp$acclim_ratio_mean * data_climate_igbp$TER_Pg_C_yr) / sum(data_climate_igbp$TER_Pg_C_yr * (data_climate_igbp$f_ratio_mean - 1))
paired <- data %>%
  filter(is.finite(f_ratio), is.finite(fa50_ratio)) %>%
  mutate(u = (fa50_ratio - f_ratio) - R * (f_ratio - 1))

climate_sd <- paired %>%
  group_by(Climate_class_new) %>%
  summarise(sd_u_climate = sd(u), .groups = "drop")

group_sd <- paired %>%
  group_by(Climate_class_new, IGBP_new) %>%
  summarise(n_pair = n(), sd_u = sd(u), .groups = "drop")

se_data <- data_climate_igbp %>%
  left_join(group_sd, by = c("Climate_class_new", "IGBP_new")) %>%
  left_join(climate_sd, by = "Climate_class_new") %>%
  mutate(sd_u_used = if_else(n_pair < 4, sd_u_climate, sd_u))

acclim_ratio_se <- with(
  se_data,
  sqrt(sum((TER_Pg_C_yr * sd_u_used / sqrt(n_pair))^2)) / abs(D)
)
R
acclim_ratio_se
# use 1: globally: -11.2% +/- 7.24% pp

# use regressed value: globally: -11.02% +/- 6.31% pp

