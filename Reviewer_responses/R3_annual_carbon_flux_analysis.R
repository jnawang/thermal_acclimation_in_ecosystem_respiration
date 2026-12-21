# Compile annual fluxes and compare trends at all study sites.
# Open this script in RStudio, edit the settings below, and click Source.
library(data.table)
library(mblm)

#---------------------------- User settings ----------------------------------
plot_only <- TRUE                  # FALSE: recalculate the three CSV files
figure_group <- "enhancing_north"   # "enhancing_north" (13 sites) or "compensating" (22)
reuse_daynight <- TRUE             # Reuse existing annual daytime/nighttime table when recalculating
min_coverage <- 0.80               # Minimum coverage for valid subhourly flux estimates
raw_dir <- "/Volumes/WZZ_disk/Thermal_Acclimation"
#-----------------------------------------------------------------------------

# Locate the project from either the project root or Reviewer_responses.
project_dir <- if (file.exists(file.path("data", "site_info.csv"))) "." else ".."
stopifnot(file.exists(file.path(project_dir, "data", "site_info.csv")))
output_dir <- file.path(project_dir, "Reviewer_responses")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
shuttle_dir <- file.path(raw_dir, "SiteData", "FLUXNET_Shuttle09102026", "unzip")
setDTthreads(2)

site_info <- fread(file.path(project_dir, "data", "site_info.csv"))
stopifnot(!anyDuplicated(site_info$site_ID))
shuttle_sites <- site_info[source == "FLUXNET_Shuttle", site_ID]
find_files <- function(pattern) {
  files <- list.files(shuttle_dir, pattern = pattern, full.names = TRUE, recursive = TRUE)
  files <- files[!startsWith(basename(files), "._")]
  ids <- sub("^[^_]+_([^_]+)_FLUXNET_.*$", "\\1", basename(files))
  split(files, ids)
}
yy_files <- find_files("_FLUXNET_FLUXMET_YY_.*[.]csv$")
hh_files <- find_files("_FLUXNET_FLUXMET_(HH|HR)_.*[.]csv$")
metrics <- c("GPP_NT", "RECO_NT", "GPP_DT", "RECO_DT", "NEE")
na_values <- c("", "NA", "-9999", "-9999.0")
valid_num <- function(x) {
  x <- as.numeric(x)
  x[!is.finite(x) | x <= -9990] <- NA_real_
  x
}
get_col <- function(d, name) {
  if (name %in% names(d)) valid_num(d[[name]]) else rep(NA_real_, nrow(d))
}
read_annual <- function(d, source) {
  out <- d[, .(site_ID, YEAR = as.integer(TIMESTAMP))]
  for (metric in metrics) {
    vut <- get_col(d, paste0(metric, "_VUT_REF"))
    cut <- get_col(d, paste0(metric, "_CUT_REF"))
    out[, (metric) := fcoalesce(vut, cut)]
    out[, (paste0(metric, "_ustar")) := fifelse(!is.na(vut), "VUT", fifelse(!is.na(cut), "CUT", NA_character_))]
  }
  out[, source := source]
  out
}
read_shuttle_annual <- function(site) {
  files <- yy_files[[site]]
  if (!length(files)) return(NULL)
  stopifnot(length(files) == 1L)
  d <- fread(files, na.strings = na_values)
  d[, site_ID := site]
  read_annual(d, "FLUXNET_Shuttle")
}
if (!plot_only) {
  shuttle_annual <- rbindlist(lapply(site_info$site_ID, read_shuttle_annual))
  previous <- fread(file.path(raw_dir, "a_YY_carbon_flux_all.csv"), na.strings = na_values)
  previous_annual <- read_annual(previous[site_ID %in% site_info$site_ID], "previous")
  keys <- c("site_ID", "YEAR")
  stopifnot(!anyNA(shuttle_annual[, ..keys]), !anyNA(previous_annual[, ..keys]),
            !anyDuplicated(shuttle_annual[, ..keys]), !anyDuplicated(previous_annual[, ..keys]))
  combined <- merge(shuttle_annual, previous_annual, by = keys, all = TRUE,
                    suffixes = c("_shuttle", "_previous"))
  annual <- combined[, ..keys]
  # Prefer complete, within-source GPP–RECO pairs separately for each partition.
  for (method in c("NT", "DT")) {
    pair <- paste0(c("GPP_", "RECO_"), method)
    use_s <- Reduce(`&`, lapply(paste0(pair, "_shuttle"), function(x) is.finite(combined[[x]])))
    use_p <- Reduce(`&`, lapply(paste0(pair, "_previous"), function(x) is.finite(combined[[x]])))
    annual[, (paste0("source_", method)) := fifelse(use_s, "FLUXNET_Shuttle", fifelse(use_p, "previous", NA_character_))]
    for (metric in pair) {
      annual[, (metric) := fifelse(use_s, combined[[paste0(metric, "_shuttle")]],
                                   fifelse(use_p, combined[[paste0(metric, "_previous")]], NA_real_))]
      annual[, (paste0(metric, "_ustar")) := fifelse(use_s, combined[[paste0(metric, "_ustar_shuttle")]],
                                                     fifelse(use_p, combined[[paste0(metric, "_ustar_previous")]], NA_character_))]
    }
  }
  annual[, NEE := fcoalesce(combined$NEE_shuttle, combined$NEE_previous)]
  annual[, source_NEE := fifelse(is.finite(combined$NEE_shuttle), "FLUXNET_Shuttle", fifelse(is.finite(combined$NEE_previous), "previous", NA_character_))]
  annual[, NEE_ustar := fifelse(is.finite(combined$NEE_shuttle), combined$NEE_ustar_shuttle, combined$NEE_ustar_previous)]
  # Fill missing annual NEE for SN-Dhr using the AC climatology method of 03_01.
  # Use the qualified measurement years only and retain the original annual product when available.
  sn_ac <- fread(file.path(raw_dir, "RespirationData", "SN-Dhr_ac.csv"))
  sn_good_years <- sort(unique(fread(file.path(raw_dir, "RespirationData", "SN-Dhr_nightNEE.csv"), select = "YEAR")$YEAR))
  sn_ac[, NEE_uStar_f := valid_num(NEE_uStar_f)]
  sn_climatology <- sn_ac[, .(NEE_climatology = mean(NEE_uStar_f, na.rm = TRUE)), by = .(DOY, HOUR, MINUTE)]
  sn_ac <- merge(sn_ac, sn_climatology, by = c("DOY", "HOUR", "MINUTE"), all.x = TRUE)
  sn_ac[, NEE_complete := fcoalesce(NEE_uStar_f, NEE_climatology)]
  sn_annual <- sn_ac[YEAR %in% sn_good_years, .(
    NEE_AC = if (all(is.finite(NEE_complete))) sum(NEE_complete) * 1800 * 12 / 1e6 else NA_real_,
    NEE_ac_original_coverage = mean(is.finite(NEE_uStar_f))
  ), by = YEAR]
  # SN-Dhr: supplement annual NEE only when original half-hourly coverage exceeds 80%.
  sn_annual <- sn_annual[NEE_ac_original_coverage > 0.80]
  annual[, NEE_ac_original_coverage := NA_real_]
  for (i in seq_len(nrow(sn_annual))) {
    year <- sn_annual$YEAR[i]
    annual[site_ID == "SN-Dhr" & YEAR == year & is.na(NEE) & is.finite(sn_annual$NEE_AC[i]),
           `:=`(NEE = sn_annual$NEE_AC[i], source_NEE = "RespirationData_AC_climatology", NEE_ac_original_coverage = sn_annual$NEE_ac_original_coverage[i])]
  }
  annual <- merge(site_info[, .(site_ID, IGBP, Climate_class, site_source = source)], annual, by = "site_ID", all.y = TRUE)
  setcolorder(annual, c("site_ID", "IGBP", "Climate_class", "site_source", "YEAR", metrics))
  setorder(annual, site_ID, YEAR)
  fwrite(annual, file.path(output_dir, "annual_carbon_flux.csv"), na = "NA")
  cat("Annual flux:", uniqueN(annual$site_ID), "sites,", nrow(annual), "site-years\n")
}

# Extract only the needed subhourly columns; retain just annual statistics.
mean_finite <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
aggregate_subhourly <- function(site) {
  files <- hh_files[[site]]
  if (length(files) != 1L) stop("Expected exactly one hourly or half-hourly file for ", site)
  f <- files[1L]
  cols <- names(fread(f, nrows = 0L))
  required <- c("TIMESTAMP_START", "NIGHT")
  if (!all(required %in% cols)) stop("Missing timestamp or NIGHT for ", site)
  want <- intersect(c(required, "NEE_VUT_REF", "NEE_CUT_REF", "NEE_VUT_REF_QC", "NEE_CUT_REF_QC"), cols)
  if (!any(c("NEE_VUT_REF", "NEE_CUT_REF") %in% want)) stop("No NEE column for ", site)
  d <- fread(f, select = want, colClasses = list(character = "TIMESTAMP_START"), na.strings = na_values)
  if (anyNA(d$TIMESTAMP_START) || anyDuplicated(d$TIMESTAMP_START)) stop("Invalid or duplicate timestamp for ", site)
  year <- as.integer(substr(d$TIMESTAMP_START, 1L, 4L))
  if (anyNA(year)) stop("Invalid year for ", site)
  vut <- get_col(d, "NEE_VUT_REF")
  cut <- get_col(d, "NEE_CUT_REF")
  qc <- fifelse(is.finite(vut), get_col(d, "NEE_VUT_REF_QC"), get_col(d, "NEE_CUT_REF_QC"))
  d <- data.table(YEAR = year, NIGHT = as.integer(d$NIGHT), NEE = fcoalesce(vut, cut), QC = qc,
                  VUT = is.finite(vut))
  steps_per_day <- if (grepl("_FLUXMET_HH_", basename(f), fixed = TRUE)) 48L else 24L
  out <- d[, {
    day <- which(NIGHT == 0L)
    night <- which(NIGHT == 1L)
    .(n_records = .N, n_day = length(day), n_night = length(night),
      n_day_valid = sum(is.finite(NEE[day])), n_night_valid = sum(is.finite(NEE[night])),
      NEE_day_raw = mean_finite(NEE[day]), NEE_night_raw = mean_finite(NEE[night]),
      n_day_VUT = sum(VUT[day]), n_night_VUT = sum(VUT[night]),
      day_measured_fraction = mean_finite(as.numeric(QC[day] == 0)),
      night_measured_fraction = mean_finite(as.numeric(QC[night] == 0)))
  }, by = YEAR]
  out[, `:=`(site_ID = site, timestep_minutes = 1440L / steps_per_day,
            n_expected = as.integer(as.Date(paste0(YEAR + 1L, "-01-01")) - as.Date(paste0(YEAR, "-01-01"))) * steps_per_day)]
  out[, `:=`(calendar_coverage = n_records / n_expected,
            day_coverage = fifelse(n_day > 0L, n_day_valid / n_day, NA_real_),
            night_coverage = fifelse(n_night > 0L, n_night_valid / n_night, NA_real_))]
  # Keep unfiltered estimates in the output for inspection; use coverage-screened means for trends.
  out[, `:=`(NEE_day = fifelse(calendar_coverage >= min_coverage & day_coverage >= min_coverage, NEE_day_raw, NA_real_),
            NEE_night = fifelse(calendar_coverage >= min_coverage & night_coverage >= min_coverage, NEE_night_raw, NA_real_))]
  out
}
# Supplement non-Shuttle sites using their gap-filled AC files.
aggregate_ac <- function(site) {
  file <- file.path(raw_dir, "RespirationData", paste0(site, "_ac.csv"))
  cols <- names(fread(file, nrows = 0L))
  required <- c("YEAR", "MONTH", "DAY", "HOUR", "MINUTE", "daytime", "NEE_uStar_f")
  stopifnot(all(required %in% cols))
  d <- fread(file, select = intersect(c(required, "NEE_gf"), cols), na.strings = na_values)
  stopifnot(!anyDuplicated(d[, .(YEAR, MONTH, DAY, HOUR, MINUTE)]), !anyNA(d$daytime))
  d[, daytime := as.logical(daytime)]
  d[, NEE := fcoalesce(get_col(d, "NEE_uStar_f"), get_col(d, "NEE_gf"))]
  steps_per_day <- if (length(unique(d$MINUTE)) > 1L) 48L else 24L
  out <- d[, .(n_records = .N, n_day = sum(daytime), n_night = sum(!daytime),
               n_day_valid = sum(daytime & is.finite(NEE)), n_night_valid = sum(!daytime & is.finite(NEE)),
               NEE_day_raw = mean_finite(NEE[daytime]), NEE_night_raw = mean_finite(NEE[!daytime])), by = YEAR]
  # The AC files do not report the Shuttle VUT/CUT or QC metadata.
  out[, `:=`(n_day_VUT = NA_integer_, n_night_VUT = NA_integer_,
             day_measured_fraction = NA_real_, night_measured_fraction = NA_real_,
             site_ID = site, timestep_minutes = 1440L / steps_per_day,
             n_expected = as.integer(as.Date(paste0(YEAR + 1L, "-01-01")) - as.Date(paste0(YEAR, "-01-01"))) * steps_per_day)]
  out[, `:=`(calendar_coverage = n_records / n_expected,
             day_coverage = fifelse(n_day > 0L, n_day_valid / n_day, NA_real_),
             night_coverage = fifelse(n_night > 0L, n_night_valid / n_night, NA_real_))]
  out[, `:=`(NEE_day = fifelse(calendar_coverage >= min_coverage & day_coverage >= min_coverage, NEE_day_raw, NA_real_),
             NEE_night = fifelse(calendar_coverage >= min_coverage & night_coverage >= min_coverage, NEE_night_raw, NA_real_),
             NEE_source = "RespirationData_AC")]
  out
}

if (!plot_only) {
  checkpoint <- file.path(output_dir, ".daynight_checkpoint.rds")
  daynight_file <- file.path(output_dir, "annual_daytime_nighttime_NEE.csv")
  if (reuse_daynight && file.exists(daynight_file)) {
    daynight <- fread(daynight_file, na.strings = "NA")[site_ID %in% shuttle_sites]
    stopifnot(setequal(daynight$site_ID, shuttle_sites))
    daynight[, intersect(c("IGBP", "Climate_class"), names(daynight)) := NULL]
  } else {
    if (file.exists(checkpoint)) {
      results <- readRDS(checkpoint)
    } else {
      results <- list()
    }
    for (i in seq_along(shuttle_sites)) {
      site <- shuttle_sites[i]
      if (site %in% names(results)) next
      cat(sprintf("Day/night %d/%d %s\n", i, length(shuttle_sites), site))
      flush.console()
      results[[site]] <- aggregate_subhourly(site)
      tmp <- paste0(checkpoint, ".tmp")
      saveRDS(results, tmp)
      stopifnot(file.rename(tmp, checkpoint))
    }
    daynight <- rbindlist(results, use.names = TRUE)
  }
  daynight[, NEE_source := "FLUXNET_Shuttle"]
  extra_ac <- rbindlist(lapply(c("US-SRS", "ZA-Kru", "US-Ha2", "US-Cwt"), aggregate_ac))
  daynight <- rbindlist(list(daynight, extra_ac), use.names = TRUE)
  daynight <- merge(site_info[, .(site_ID, IGBP, Climate_class)], daynight, by = "site_ID", all.y = TRUE)
  setcolorder(daynight, c("site_ID", "IGBP", "Climate_class", "YEAR", "NEE_day", "NEE_night"))
  setorder(daynight, site_ID, YEAR)
  fwrite(daynight, file.path(output_dir, "annual_daytime_nighttime_NEE.csv"), na = "NA")
  cat("Day/night:", uniqueN(daynight$site_ID), "sites,", nrow(daynight), "site-years\n")
}

# Sen's slope as specified by the user.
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
cal_lm <- function(time, y) {
  keep <- is.finite(time) & is.finite(y)
  if (length(unique(time[keep])) < 2L) return(c(slope = NA_real_, p_value = NA_real_, R2 = NA_real_))
  fit <- suppressWarnings(summary(lm(y[keep] ~ time[keep])))
  c(slope = fit$coefficients[2L, 1L], p_value = fit$coefficients[2L, 4L], R2 = fit$r.squared)
}
summarise_series <- function(d, metric) {
  time <- d$YEAR
  y <- d[[metric]]
  keep <- is.finite(time) & is.finite(y)
  time <- time[keep]
  y <- y[keep]
  order_year <- order(time)
  time <- time[order_year]
  y <- y[order_year]
  n <- length(y)
  absolute_lm <- cal_lm(time, y)
  absolute_sen <- cal_sens_slope(time, y)
  rel <- startsWith(metric, "GPP_") || startsWith(metric, "RECO_")
  relative_lm <- c(slope = NA_real_, p_value = NA_real_, R2 = NA_real_)
  relative_sen <- c(slope = NA_real_, p_value = NA_real_)
  positive <- y > 0
  n_relative <- if (rel) sum(positive) else NA_integer_
  control <- if (rel && any(positive)) median(y[positive]) else NA_real_
  if (rel && any(positive)) {
    log_y <- log(y[positive] / control)
    relative_lm <- cal_lm(time[positive], log_y)
    relative_sen <- cal_sens_slope(time[positive], log_y)
  }
  first <- if (n >= 5L) head(seq_len(n), 5L) else integer()
  last <- if (n >= 5L) tail(seq_len(n), 5L) else integer()
  mean_first <- if (length(first)) mean(y[first]) else NA_real_
  mean_last <- if (length(last)) mean(y[last]) else NA_real_
  data.table(variable = metric,
             units = if (metric %in% c("NEE_day", "NEE_night")) "umol CO2 m-2 s-1" else "g C m-2 yr-1",
             n_years = n, min_year = if (n) min(time) else NA_integer_, max_year = if (n) max(time) else NA_integer_,
             OLS_slope = absolute_lm[["slope"]], OLS_p = absolute_lm[["p_value"]], OLS_R2 = absolute_lm[["R2"]],
             Sen_slope = absolute_sen[["slope"]], Sen_p = absolute_sen[["p_value"]],
             n_relative_years = n_relative, median_control = control,
             OLS_log_slope = relative_lm[["slope"]], OLS_log_p = relative_lm[["p_value"]], OLS_log_R2 = relative_lm[["R2"]],
             Sen_log_slope = relative_sen[["slope"]], Sen_log_p = relative_sen[["p_value"]],
             first5_years = if (length(first)) paste(time[first], collapse = ",") else NA_character_,
             last5_years = if (length(last)) paste(time[last], collapse = ",") else NA_character_,
             overlap_years = if (length(first)) length(intersect(first, last)) else NA_integer_,
             first5_mean = mean_first, last5_mean = mean_last, difference = mean_last - mean_first)
}
if (!plot_only) {
  site_results <- lapply(site_info$site_ID, function(site) {
    a <- annual[site_ID == site]
    b <- daynight[site_ID == site]
    res <- rbindlist(c(lapply(metrics, function(v) summarise_series(a, v)),
                      lapply(c("NEE_day", "NEE_night"), function(v) summarise_series(b, v))))
    res[, site_ID := site]
    res
  })
  summary <- rbindlist(site_results)
  summary <- merge(site_info[, .(site_ID, IGBP, Climate_class, site_source = source)], summary, by = "site_ID")
  setcolorder(summary, c("site_ID", "IGBP", "Climate_class", "site_source", "variable"))
  setorder(summary, site_ID, variable)
  stopifnot(nrow(summary) == nrow(site_info) * 7L,
            !anyDuplicated(annual[, .(site_ID, YEAR)]), !anyDuplicated(daynight[, .(site_ID, YEAR)]))
  fwrite(summary, file.path(output_dir, "site_flux_trends_and_period_comparisons.csv"), na = "NA")
  unlink(checkpoint)
  cat("Completed", nrow(summary), "site-variable records.\n")
}

#----------------------------------------------Started to do analysis----------------------------------------------------
# Identify sites with compensating total TAS in the expanded dryland group.
# When running only the plotting section from the project root, look in
# Reviewer_responses if the trend CSV is not in the current output folder.
if (!file.exists(file.path(output_dir, "site_flux_trends_and_period_comparisons.csv"))) {
  reviewer_dir <- file.path(project_dir, "Reviewer_responses")
  if (file.exists(file.path(reviewer_dir, "site_flux_trends_and_period_comparisons.csv"))) {
    output_dir <- reviewer_dir
  } else {
    stop("Cannot locate site_flux_trends_and_period_comparisons.csv. Run the data preparation first.")
  }
}
site_flux_trends <- read.csv(file.path(output_dir, "site_flux_trends_and_period_comparisons.csv"))
acclimation <- read.csv(file.path(project_dir, "data", "TS_acclimation_data.csv"))
extra_sites <- c("CN-You", "CN-HeM", "CN-Sdq", "CN-Dsh")        # low-productivity sites, sits with GPP < 300 g C m⁻² yr⁻¹
sites_compensating <- with(acclimation, site_ID[which((Climate_class %in% c("BSh", "BSk", "BWk", "BWh") |
                                              site_ID %in% extra_sites) & TAS_tot < 0 & TAS_totp < 0.05)])

#-------------------------------------------------------------------------------
# Figures: carbon flux trends and first-versus-last-five-year comparisons.
# The figure group is selected in the User settings at the top of the script.
#-------------------------------------------------------------------------------
library(ggplot2)
library(patchwork)

stopifnot(figure_group %in% c("enhancing_north", "compensating"))
use_active_season <- figure_group == "enhancing_north"
if (use_active_season) {
  plot_sites <- with(acclimation, site_ID[which(LAT > 40 & TAS_tot > 0 & TAS_totp < 0.05)])
  figure_prefix <- paste0("enhancing_north40_", length(plot_sites), "_sites_")
  figure_subtitle <- paste0("Significant positive total TAS north of 40°N (TS-based; ", length(plot_sites), " sites)")
  trend_title <- "Carbon flux trends at northern sites with enhancing thermal responses"
} else {
  plot_sites <- sites_compensating
  figure_prefix <- paste0("expanded_", length(plot_sites), "_sites_")
  figure_subtitle <- paste0("Significant negative total TAS (TS-based; ", length(plot_sites), " sites)")
  trend_title <- "Carbon flux trends in the expanded dryland group"
}
plot_data <- site_flux_trends[site_flux_trends$site_ID %in% plot_sites, ]

# Northern enhancing sites with insufficient whole-year NEE coverage:
# use the site-specific gStart–gEnd interval for these three sites only.
# Keep the annual source CSVs intact; these seasonal estimates enter the figures
# through plot_data. Their different period lengths are explicitly labelled.
if (use_active_season) {
  seasonal_sites <- c("DE-Akm", "RU-Ege", "IT-Cp2")
  seasons <- fread(file.path(project_dir, "data", "growing_season_feature_Shuttle.csv"))
  seasonal_results <- rbindlist(lapply(seasonal_sites, function(site) {
    season <- seasons[site_ID == site]
    stopifnot(nrow(season) == 1L)
    ac <- fread(file.path(raw_dir, "RespirationData", paste0(site, "_ac.csv")))
    ac <- ac[DOY >= season$gStart & DOY <= season$gEnd]
    ac[, NEE_uStar_f := valid_num(NEE_uStar_f)]
    ac[, daytime := as.logical(daytime)]
    # Reconstruct remaining gaps with the same DOY/hour/minute climatology as 03_01.
    # Only include seasonal NEE totals when original coverage exceeds 80%.
    ac[, NEE_climatology := mean_finite(NEE_uStar_f), by = .(DOY, HOUR, MINUTE)]
    ac[, NEE_complete := fcoalesce(NEE_uStar_f, NEE_climatology)]
    step_minutes <- if (uniqueN(ac$MINUTE) > 1L) 30L else 60L
    expected <- (season$gEnd - season$gStart + 1L) * 1440L / step_minutes
    season_year <- ac[, {
      day <- which(daytime)
      night <- which(!daytime)
      full_coverage <- sum(is.finite(NEE_uStar_f)) / expected
      day_coverage <- if (length(day)) mean(is.finite(NEE_uStar_f[day])) else 0
      night_coverage <- if (length(night)) mean(is.finite(NEE_uStar_f[night])) else 0
      complete_season <- .N == expected
      .(NEE = if (complete_season && full_coverage > min_coverage && all(is.finite(NEE_complete)))
          sum(NEE_complete) * step_minutes * 60 * 12 / 1e6 else NA_real_,
        NEE_day = if (complete_season && day_coverage > min_coverage) mean_finite(NEE_uStar_f[day]) else NA_real_,
        NEE_night = if (complete_season && night_coverage > min_coverage) mean_finite(NEE_uStar_f[night]) else NA_real_)
    }, by = YEAR]
    # Obtain paired GPP and RECO for both partitioning methods from the original
    # half-hourly Shuttle file. Preserve the VUT-over-CUT preference and use
    # the same active-season boundaries and >80% paired coverage requirement.
    files <- hh_files[[site]]
    stopifnot(length(files) == 1L)
    partition_metrics <- c("GPP_NT", "RECO_NT", "GPP_DT", "RECO_DT")
    partition_cols <- c("TIMESTAMP_START", paste0(rep(partition_metrics, each = 2L),
                                                rep(c("_VUT_REF", "_CUT_REF"), 4L)))
    available_cols <- names(fread(files[1L], nrows = 0L))
    subhourly <- fread(files[1L], select = intersect(partition_cols, available_cols),
                       colClasses = list(character = "TIMESTAMP_START"), na.strings = na_values)
    subhourly[, `:=`(YEAR = as.integer(substr(TIMESTAMP_START, 1L, 4L)),
                     DOY = as.integer(format(as.Date(substr(TIMESTAMP_START, 1L, 8L), "%Y%m%d"), "%j")),
                     HOUR = as.integer(substr(TIMESTAMP_START, 9L, 10L)),
                     MINUTE = as.integer(substr(TIMESTAMP_START, 11L, 12L)))]
    subhourly <- subhourly[DOY >= season$gStart & DOY <= season$gEnd]
    for (metric in partition_metrics) {
      subhourly[, (metric) := fcoalesce(get_col(subhourly, paste0(metric, "_VUT_REF")),
                                        get_col(subhourly, paste0(metric, "_CUT_REF")))]
    }
    # Screen each partitioning method as a pair. Fill only gaps in qualified
    # seasons using the same DOY/hour/minute climatology applied above to NEE.
    for (method in c("NT", "DT")) {
      pair <- paste0(c("GPP_", "RECO_"), method)
      incomplete <- !is.finite(subhourly[[pair[1L]]]) | !is.finite(subhourly[[pair[2L]]])
      subhourly[incomplete, (pair) := NA_real_]
      coverage_name <- paste0("coverage_", method)
      subhourly[, (coverage_name) := sum(is.finite(get(pair[1L]))) / expected, by = YEAR]
      for (metric in pair) {
        climatology <- paste0(metric, "_climatology")
        complete <- paste0(metric, "_complete")
        subhourly[, (climatology) := mean_finite(get(metric)), by = .(DOY, HOUR, MINUTE)]
        subhourly[, (complete) := fcoalesce(get(metric), get(climatology))]
      }
    }
    partition_year <- subhourly[, .(
      GPP_NT = if (.N == expected && first(coverage_NT) > min_coverage && all(is.finite(GPP_NT_complete)))
        sum(GPP_NT_complete) * step_minutes * 60 * 12 / 1e6 else NA_real_,
      RECO_NT = if (.N == expected && first(coverage_NT) > min_coverage && all(is.finite(RECO_NT_complete)))
        sum(RECO_NT_complete) * step_minutes * 60 * 12 / 1e6 else NA_real_,
      GPP_DT = if (.N == expected && first(coverage_DT) > min_coverage && all(is.finite(GPP_DT_complete)))
        sum(GPP_DT_complete) * step_minutes * 60 * 12 / 1e6 else NA_real_,
      RECO_DT = if (.N == expected && first(coverage_DT) > min_coverage && all(is.finite(RECO_DT_complete)))
        sum(RECO_DT_complete) * step_minutes * 60 * 12 / 1e6 else NA_real_
    ), by = YEAR]
    season_year <- merge(season_year, partition_year, by = "YEAR", all = TRUE)
    result <- rbindlist(lapply(c(partition_metrics, "NEE", "NEE_day", "NEE_night"), function(metric) {
      summarise_series(season_year, metric)
    }))
    result[, site_ID := site]
    result[variable %in% c(partition_metrics, "NEE"), units := "g C m-2 active season-1"]
    result
  }))
  seasonal_results <- merge(site_info[, .(site_ID, IGBP, Climate_class, site_source = source)],
                            seasonal_results, by = "site_ID")
  plot_data <- rbind(plot_data[!plot_data$site_ID %in% seasonal_sites, ],
                     as.data.frame(seasonal_results)[, names(plot_data)])
  print(seasonal_results[, .(site_ID, variable, n_years, OLS_slope, Sen_slope, difference)])
}


# Use all finite site estimates in each one-sample t-test. The filled circle
# represents marginal significance. Remove 1.5-IQR outliers only from the plot.
significance_label <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
    ifelse(p < 0.05, "*", ifelse(p < 0.10, "●", "ns")))))
}
within_boxplot_whiskers <- function(values) {
  bounds <- boxplot.stats(values, coef = 1.5)$stats[c(1L, 5L)]
  values >= bounds[1L] & values <= bounds[2L]
}
plot_caption <- paste0(
  "One-sample t-tests use all available sites (n). Outliers omitted from display only (1.5×IQR).\n",
  "ns: p ≥ 0.10; ●: 0.05 ≤ p < 0.10; * p < 0.05; ** p < 0.01; *** p < 0.001."
)
if (use_active_season) {
  plot_caption <- paste0(plot_caption, "\nDE-Akm, RU-Ege and IT-Cp2: active-season fluxes (GPP, ER, NEP); other sites: whole-year fluxes.")
}
plot_theme <- theme_bw(base_size = 13) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "#F2F3F3", color = "grey25"),
        strip.text = element_text(face = "bold", size = 11),
        plot.title = element_text(face = "bold", size = 17),
        plot.subtitle = element_text(size = 12), axis.text.x = element_text(size = 11),
        plot.caption = element_text(hjust = 0, size = 9))

# Both annual and daytime NEP are the negative of NEE. Nighttime ER is
# approximated by nighttime NEE. The flux values retain their original units.
flux_sign <- ifelse(plot_data$variable %in% c("NEE", "NEE_day"), -1, 1)
flux_labels <- c(GPP_DT = "GPP_DT", GPP_NT = "GPP_NT", RECO_DT = "ER_DT",
                 RECO_NT = "ER_NT", NEE_day = "Daytime NEP",
                 NEE_night = "Nighttime ER", NEE = if (use_active_season) "Period NEP" else "Annual NEP")

# Figure 1: absolute annual trends for GPP and ER (top), and daytime NEP,
# nighttime ER and annual NEP (bottom). Annual NEP needs its own y-axis units.
trend_panels <- c(if (use_active_season) "GPP and ER total trends (g C m⁻² yr⁻¹)" else "Annual GPP and ER trends (g C m⁻² yr⁻²)",
                  "Daytime NEP and nighttime ER (µmol CO₂ m⁻² s⁻¹ yr⁻¹)",
                  if (use_active_season) "NEP total trend (g C m⁻² yr⁻¹)" else "Annual NEP (g C m⁻² yr⁻²)")
trend_panel_index <- c(GPP_DT = 1L, GPP_NT = 1L, RECO_DT = 1L, RECO_NT = 1L,
                       NEE_day = 2L, NEE_night = 2L, NEE = 3L)
trend_data <- rbind(
  data.frame(site_ID = plot_data$site_ID, variable = plot_data$variable,
             method = "Linear regression", slope = flux_sign * plot_data$OLS_slope),
  data.frame(site_ID = plot_data$site_ID, variable = plot_data$variable,
             method = "Sen’s slope", slope = flux_sign * plot_data$Sen_slope)
)
trend_data <- trend_data[is.finite(trend_data$slope), ]
trend_data$panel <- trend_panels[trend_panel_index[trend_data$variable]]
trend_groups <- split(trend_data, list(trend_data$variable, trend_data$method), drop = TRUE)

# Calculate significance BEFORE filtering the points that will appear in the boxes.
trend_tests <- do.call(rbind, lapply(trend_groups, function(d) {
  data.frame(variable = d$variable[1L], method = d$method[1L], panel = d$panel[1L],
             n = nrow(d), mean = mean(d$slope), p = t.test(d$slope, mu = 0)$p.value)
}))
trend_display <- do.call(rbind, lapply(trend_groups, function(d) {
  d[within_boxplot_whiskers(d$slope), ]
}))
method_colors <- c("Linear regression" = "#287E96", "Sen’s slope" = "#D4813D")
point_colors <- c("Linear regression" = "#18566B", "Sen’s slope" = "#98511D")
prepare_trend_labels <- function(d) {
  d$label <- factor(flux_labels[d$variable], levels = unname(flux_labels))
  d$method <- factor(d$method, levels = names(method_colors))
  d
}
trend_display <- prepare_trend_labels(trend_display)
trend_tests <- prepare_trend_labels(trend_tests)
trend_tests$annotation <- paste0(significance_label(trend_tests$p), "\n(n=", trend_tests$n, ")")
for (panel in trend_panels) {
  limits <- range(c(0, trend_display$slope[trend_display$panel == panel]))
  trend_tests$y[trend_tests$panel == panel] <- limits[2L] + 0.10 * diff(limits)
}

plot_trend_panel <- function(panel) {
  ggplot(trend_display[trend_display$panel == panel, ], aes(label, slope, fill = method)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey45", linewidth = 0.5) +
    geom_boxplot(width = 0.66, position = position_dodge(width = 0.76),
                 outlier.shape = NA, alpha = 0.72, linewidth = 0.55) +
    geom_point(aes(color = method), position = position_jitterdodge(jitter.width = 0.12,
               dodge.width = 0.76, seed = 11), size = 1.9, alpha = 0.72, stroke = 0) +
    geom_text(data = trend_tests[trend_tests$panel == panel, ],
              aes(x = label, y = y, label = annotation, group = method),
              inherit.aes = FALSE, position = position_dodge(width = 0.76),
              size = 3.35, lineheight = 1.05, vjust = 0) +
    facet_wrap(~panel, scales = "free") +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.17))) +
    scale_fill_manual(values = method_colors) +
    scale_color_manual(values = point_colors, guide = "none") +
    labs(x = NULL, y = "Trend estimate", fill = NULL) + plot_theme
}

trend_figure <- plot_trend_panel(trend_panels[1L]) /
  (plot_trend_panel(trend_panels[2L]) + plot_trend_panel(trend_panels[3L]) +
     plot_layout(widths = c(2, 1))) +
  plot_layout(heights = c(1, 1), guides = "collect") +
  plot_annotation(title = trend_title,
                  subtitle = figure_subtitle, caption = plot_caption,
                  theme = theme(plot.title = element_text(face = "bold", size = 17),
                                plot.subtitle = element_text(size = 12),
                                plot.caption = element_text(hjust = 0, size = 9))) &
  theme(legend.position = "top")
ggsave(file.path(output_dir, paste0(figure_prefix, "flux_trends_boxplots.png")),
       trend_figure, width = 12, height = 7.8, dpi = 250, bg = "white")

# Figure 2: compare the first and last five valid annual records within each site.
# The periods may overlap. SN-Dhr has exactly five annual records when its
# original NEE coverage is required to exceed 80%, so its annual NEP difference
# is zero because both periods use the same years. Keep all pairs in the tests.
period_data <- plot_data[plot_data$variable %in% c("NEE", "NEE_day", "NEE_night") &
                          is.finite(plot_data$first5_mean) & is.finite(plot_data$last5_mean), ]
period_sign <- ifelse(period_data$variable == "NEE_night", 1, -1)
period_data$first <- period_sign * period_data$first5_mean
period_data$last <- period_sign * period_data$last5_mean
period_data$change <- period_data$last - period_data$first
period_panels <- c(NEE_day = "Daytime NEP (µmol CO₂ m⁻² s⁻¹)",
                   NEE_night = "Nighttime ER (µmol CO₂ m⁻² s⁻¹)",
                   NEE = if (use_active_season) "NEP total (g C m⁻² per period)" else "Annual NEP (g C m⁻² yr⁻¹)")
period_labels <- c(first = "First 5 years", last = "Last 5 years", change = "Last − first")
period_groups <- split(period_data, period_data$variable)

# Convert the paired wide table to a long table for plotting and testing.
long_period_data <- function(groups) {
  do.call(rbind, lapply(groups, function(d) {
    do.call(rbind, lapply(names(period_labels), function(v) {
      data.frame(site_ID = d$site_ID, panel = unname(period_panels[d$variable]),
                 period = unname(period_labels[v]), flux = d[[v]])
    }))
  }))
}
period_all <- long_period_data(period_groups)
period_tests <- do.call(rbind, lapply(split(period_all, list(period_all$panel, period_all$period), drop = TRUE),
                                    function(d) {
  data.frame(panel = d$panel[1L], period = d$period[1L], n = nrow(d),
             mean = mean(d$flux), p = t.test(d$flux, mu = 0)$p.value)
}))

# For illustration, keep the same paired sites in the three boxes within a
# panel. A site outside any original 1.5-IQR whisker is hidden in all three boxes.
# The test above still uses every available pair, including these hidden sites.
period_display <- long_period_data(lapply(period_groups, function(d) {
  keep <- Reduce(`&`, lapply(names(period_labels), function(v) within_boxplot_whiskers(d[[v]])))
  d[keep, ]
}))
period_display$period <- factor(period_display$period, levels = unname(period_labels))
period_display$panel <- factor(period_display$panel, levels = unname(period_panels))
period_tests$period <- factor(period_tests$period, levels = unname(period_labels))
period_tests$panel <- factor(period_tests$panel, levels = unname(period_panels))
period_tests$annotation <- paste0(significance_label(period_tests$p), "\n(n=", period_tests$n, ")")
for (panel in levels(period_display$panel)) {
  limits <- range(c(0, period_display$flux[period_display$panel == panel]))
  period_tests$y[period_tests$panel == panel] <- limits[2L] + 0.08 * diff(limits)
}
period_figure <- ggplot(period_display, aes(period, flux, fill = period)) +
  geom_hline(yintercept = 0, color = "grey45", linetype = 2, linewidth = 0.5) +
  geom_boxplot(width = 0.52, outlier.shape = NA, alpha = 0.74, linewidth = 0.6) +
  geom_point(aes(color = period), position = position_jitter(width = 0.09, seed = 11),
             size = 2.1, alpha = 0.75) +
  geom_text(data = period_tests, aes(x = period, y = y, label = annotation),
            inherit.aes = FALSE, vjust = 0, size = 3.8, lineheight = 1.05) +
  facet_wrap(~panel, ncol = 3, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.07, 0.22))) +
  scale_fill_manual(values = c("First 5 years" = "#7196A5", "Last 5 years" = "#287E96", "Last − first" = "#D4813D")) +
  scale_color_manual(values = c("First 5 years" = "#4B6570", "Last 5 years" = "#18566B", "Last − first" = "#98511D")) +
  labs(title = "Changes in net ecosystem productivity and nighttime respiration",
       subtitle = figure_subtitle, x = NULL, y = "Carbon flux",
       caption = if ("SN-Dhr" %in% plot_sites) paste0(plot_caption, "\nSN-Dhr: >80% original annual NEE coverage; the five annual NEP years overlap fully.") else plot_caption) +
  plot_theme + theme(legend.position = "none")
ggsave(file.path(output_dir, paste0(figure_prefix, "NEP_first_last5_boxplots.png")),
       period_figure, width = 15, height = 6, dpi = 250, bg = "white")

# Print the full-data test results for checking and reporting.
print(trend_tests[, c("variable", "method", "n", "mean", "p")], row.names = FALSE)
print(period_tests[, c("panel", "period", "n", "mean", "p")], row.names = FALSE)

#------------------------------------------------------------------------------------
