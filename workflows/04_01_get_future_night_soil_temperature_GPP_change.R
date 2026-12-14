# This script estimates monthly nighttime air temperature change from the current (2000-2020) to the future (2041-2060). 
# Authors: Junna Wang, October, 2025

# This script needs to read data stored on data server. 
# In order to reproduce this script, you have to download data from https://www.worldclim.org/
# The raw data includes wc2.1_2.5m_tmin in 2000-2020 and wc2.1_2.5m_tmin_2041-2060 of 13 global circulation models. 

# it takes ~30min to run through this script. 

library(librarian)
shelf(dplyr, terra)
rm(list=ls())

####################Attention: change this directory based on your own directory of raw data
# dir_rawdata <- '/Volumes/MaloneLab/Research/Stability_Project/Thermal_Acclimation'
# (or set the environment variable TAS_DIR_RAWDATA)
dir_rawdata <- Sys.getenv("TAS_DIR_RAWDATA", '/Volumes/WZZ_disk/Thermal_Acclimation')
####################End Attention

site_info <- read.csv(file.path('data', 'site_info.csv'))
xy <- data.frame(x=site_info$LONG, y=site_info$LAT)

#----------------Step 1: get monthly temperature of the current period
# dir <- '/Users/jw2946/Documents/data/climate/wc2.1_2.5m_tmin/'
dir <- file.path(dir_rawdata, 'Climate', 'wc2.1_2.5m_tmin')
#
files <- list.files(dir)
base_line <- terra::rast()
for (i in 1:12) {
  if (i < 10) {
    month <- paste0(0, i)
  } else {
    month <- i
  }
  print(month)
  id <- grepl(pattern=paste0(month, '.tif$'), files)
  base_line <- c(base_line, terra::app(terra::rast(file.path(dir, files[id])), fun=mean))
}

names(base_line) <- 1:12
plot(base_line)

#----------------Step 2: get monthly temperature of the future period under emissions scenario (SSP245)
files <- list.files(path=file.path(dir_rawdata, 'Climate', 'wc2.1_2.5m_tmin_2041-2060'), pattern='.tif$', full.names = T)  # 12 future models
nfiles <- length(files)
#
ssps <- c('ssp245')            #  c('ssp126', 'ssp245', 'ssp370', 'ssp585')
for (ssp in ssps) {
  id.select <- grepl(pattern=ssp, files)
  #
  raster_list <- lapply(files[id.select], rast)
  GCM <- list()
  #
  for (i in 1:nlyr(raster_list[[1]])) {
    #  i = 1
    print(i)
    # Extract the layer from each raster
    layers <- lapply(raster_list, function(x) x[[i]])
    
    # Compute the average of layers
    GCM[[i]] <- terra::app(terra::rast(layers), fun=mean)
  }
  #
  GCM <- terra::rast(GCM)
  #
  Tmin_change2010_2050 <- GCM - base_line
  # # take a look at change in summer
  # mean(terra::values(Tmin_change2010_2050[[6]]), na.rm=T)
  #
  #----------------extract temperature change at our study sites----------------
  icell <- adjacent(Tmin_change2010_2050, cellFromXY(Tmin_change2010_2050, xy), include=TRUE)
  tmp <- terra::extract(Tmin_change2010_2050, c(icell))
  Tmin_month <- data.frame(site_ID=site_info$site_ID)
  for (i in 1:ncol(tmp)) {
    Tmin_month[,i+1] <- as.vector(tapply(tmp[,i], rep(1:nrow(xy), times=5), mean, na.rm=T))
  }
  colnames(Tmin_month)[2:13] <- paste0('Tmin', 1:12)
  write.csv(Tmin_month, file=file.path('data', paste0('Tmin_month_', ssp, '_wc.csv')), row.names=FALSE)
  #
}


############# ---- Global SSP245 GPP change by climate and dominant IGBP class ----
gpp_change_climate_igbp <- local({
  library(terra)
  library(ncdf4)
  library(CFtime)
  library(dplyr)
  
  gpp_dir <- file.path(dir_rawdata, "cmip6_gpp_netcdf")
  
  climate_map <- rast(file.path(dir_rawdata, "koppen_geiger_0p00833333.tif"))
  igbp_map <- rast(file.path(dir_rawdata, "968_Land_Cover_Class_0.25degree.nc"), subds = "land_cover_class")
  
  # Group Köppen–Geiger classes for the global GPP projection.
  # The original site groups are defined in 02_05. Include their global
  # variants here as well.
  climate_codes <- list(
    "Arid & semi-arid" = 4:7,                 # BWh, BWk, BSh, BSk
    Continental = c(17:18, 21:22, 25:26),     # Dsa–Dsb, Dwa–Dwb, Dfa–Dfb
    Mediterranean = 8:10,                    # Csa, Csb, Csc
    Subarctic = c(19:20, 23:24, 27:28),       # Dsc–Dsd, Dwc–Dwd, Dfc–Dfd
    Subtropical = 11:16,                      # Cwa–Cwc, Cfa–Cfc
    Tropical = 1:3,                           # Af, Am, Aw
    Polar = 29:30                             # ET, EF
  )
  climate_names <- names(climate_codes)
  climate_lookup <- rep(NA_integer_, 30L)
  for (i in seq_along(climate_codes)) {
    climate_lookup[climate_codes[[i]]] <- i
  }
  
  igbp_names <- c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH",
                  "SAV_WSA", "GRA", "WET")
  igbp_lookup <- c(NA_integer_, 1:7, 8L, 8L, 9L, 10L, rep(NA_integer_, 6L))
  
  groups <- expand.grid(
    Climate_class_new = climate_names, IGBP_new = igbp_names,
    stringsAsFactors = FALSE
  )
  
  # Sample the categorical climate map at 0.05 degrees to calculate area weights.
  step <- 0.05
  target <- rast(ext(-180, 180, -90, 90), resolution = step, crs = crs(climate_map))
  climate <- as.integer(values(resample(climate_map, target, method = "near"),
                               mat = FALSE))
  cells <- which(climate %in% 1:30)
  xy <- xyFromCell(target, cells)
  climate_id <- climate_lookup[climate[cells]]
  cover <- as.integer(values(igbp_map, mat = FALSE))[cellFromXY(igbp_map, xy)]
  cover[!cover %in% 0:17] <- NA_integer_
  cover_id <- igbp_lookup[cover + 1L]
  
  keep <- !is.na(climate_id) & !is.na(cover_id)
  xy <- xy[keep, , drop = FALSE]
  group_id <- climate_id[keep] + length(climate_names) * (cover_id[keep] - 1L)
  rad <- pi / 180
  area <- 6371008.8^2 * step * rad *
    (sin((xy[, 2L] + step / 2) * rad) -
       sin((xy[, 2L] - step / 2) * rad))
  
  models <- data.frame(
    model = c("BCC-CSM2-MR", "CMCC-ESM2", "EC-Earth3-Veg", "GISS-E2-1-G",
              "INM-CM5-0", "IPSL-CM6A-LR", "MPI-ESM1-2-HR", "UKESM1-0-LL"),
    member = c("r1i1p1f1", "r1i1p1f1", "r1i1p1f1", "r1i1p1f2",
               "r1i1p1f1", "r1i1p1f1", "r1i1p1f1", "r1i1p1f2"),
    grid = c("gn", "gn", "gr", "gn", "gr1", "gr", "gn", "gn")
  )
  
  month_sequence <- function(first, last) {
    format(seq(as.Date(first), as.Date(last), by = "month"), "%Y-%m")
  }
  periods <- list(
    baseline = month_sequence("2001-01-01", "2020-12-01"),
    future = month_sequence("2041-01-01", "2060-12-01")
  )
  
  wrap_lon <- function(x) (x + 180) %% 360 - 180
  
  read_grid <- function(nc) {
    lon <- as.vector(ncvar_get(nc, "lon"))
    lat <- as.vector(ncvar_get(nc, "lat"))
    lon_attr <- ncatt_get(nc, "lon", "bounds")
    lat_attr <- ncatt_get(nc, "lat", "bounds")
    
    if (lon_attr$hasatt) {
      b <- ncvar_get(nc, lon_attr$value)
      offsets <- wrap_lon(sweep(b, 2L, lon, "-"))
      lon_lower <- wrap_lon(lon + apply(offsets, 2L, min))
    } else {
      order_lon <- order(lon)
      x <- lon[order_lon]
      lon_lower <- numeric(length(lon))
      lon_lower[order_lon] <- wrap_lon(
        (x + c(tail(x, 1L) - 360, head(x, -1L))) / 2
      )
    }
    
    if (lat_attr$hasatt) {
      lat_lower <- apply(ncvar_get(nc, lat_attr$value), 2L, min)
    } else {
      order_lat <- order(lat)
      y <- lat[order_lat]
      lat_lower <- numeric(length(lat))
      lat_lower[order_lat] <- c(-90, head(y, -1L) + diff(y) / 2)
    }
    
    list(lon = lon, lat = lat, lon_lower = lon_lower, lat_lower = lat_lower)
  }
  
  model_cells <- function(grid) {
    x_order <- order(grid$lon_lower)
    y_order <- order(grid$lat_lower)
    ix <- findInterval(xy[, 1L], grid$lon_lower[x_order])
    iy <- findInterval(xy[, 2L], grid$lat_lower[y_order])
    ix[ix == 0L] <- length(x_order)
    stopifnot(all(iy > 0L))
    x_order[ix] + (y_order[iy] - 1L) * length(x_order)
  }
  
  read_model <- function(spec) {
    message("Aggregating ", spec$model)
    
    paths <- unlist(lapply(c("historical", "ssp245"), function(experiment) {
      pattern <- paste0(
        "^gpp_Lmon_", spec$model, "_", experiment, "_",
        spec$member, "_", spec$grid, "_[0-9]{6}-[0-9]{6}\\.nc$"
      )
      files <- list.files(
        file.path(gpp_dir, experiment, spec$model),
        pattern = pattern, full.names = TRUE
      )
      if (!length(files)) stop("Missing ", experiment, " files for ", spec$model)
      files
    }), use.names = FALSE)
    
    nc <- nc_open(paths[1L], readunlim = FALSE, suppress_dimvals = TRUE)
    grid <- tryCatch(read_grid(nc), finally = nc_close(nc))
    nx <- length(grid$lon)
    ny <- length(grid$lat)
    n_cells <- nx * ny
    summed <- matrix(0, nrow = n_cells, ncol = 2L)
    valid <- rep(TRUE, n_cells)
    seen <- character()
    requested <- unlist(periods, use.names = FALSE)
    
    read_one <- function(path) {
      nc <- nc_open(path, readunlim = FALSE, suppress_dimvals = TRUE)
      on.exit(nc_close(nc), add = TRUE)
      
      calendar <- ncatt_get(nc, "time", "calendar")
      t <- CFtime(
        ncatt_get(nc, "time", "units")$value,
        if (calendar$hasatt) calendar$value else "standard",
        ncvar_get(nc, "time")
      )
      dates <- substr(as_timestamp(t), 1L, 10L)
      months <- substr(dates, 1L, 7L)
      use <- months %in% requested
      if (!any(use)) return(invisible(NULL))
      
      stopifnot(
        !anyDuplicated(months[use]), !any(months[use] %in% seen),
        identical(read_grid(nc), grid),
        identical(vapply(nc$var$gpp$dim, function(d) d$name, ""),
                  c("lon", "lat", "time")),
        identical(ncatt_get(nc, "gpp", "units")$value, "kg m-2 s-1"),
        grepl("area: mean where land", ncatt_get(nc, "gpp", "cell_methods")$value,
              fixed = TRUE)
      )
      seen <<- c(seen, months[use])
      days <- month_days(t, dates)
      block_size <- max(1L, floor(32 * 1024^2 / (8 * n_cells)))
      
      for (p in seq_along(periods)) {
        rows <- which(months %in% periods[[p]])
        if (!length(rows)) next
        stopifnot(all(diff(rows) == 1L))
        for (first in seq.int(1L, length(rows), by = block_size)) {
          id <- rows[seq.int(first, min(first + block_size - 1L, length(rows)))]
          x <- matrix(ncvar_get(
            nc, "gpp", start = c(1L, 1L, id[1L]),
            count = c(nx, ny, length(id)), collapse_degen = FALSE
          ), nrow = n_cells)
          finite <- is.finite(x)
          valid <<- valid & rowSums(finite) == length(id)
          x[!finite] <- 0
          # Convert kg C m^-2 s^-1 to mean annual g C m^-2 over 20 years.
          summed[, p] <<- summed[, p] + drop(x %*% days[id]) * 86400000 / 20
        }
      }
    }
    
    for (path in paths) read_one(path)
    if (!setequal(seen, requested)) stop("Missing months for ", spec$model)
    list(model = spec$model, cell = model_cells(grid), gpp = summed, valid = valid)
  }
  
  results <- lapply(seq_len(nrow(models)), function(i) read_model(models[i, ]))
  
  # Compare the same land area in both periods and across all eight models.
  shared <- Reduce(`&`, lapply(results, function(r) r$valid[r$cell]))
  stopifnot(any(shared))
  shared_area <- rowsum(area[shared], group_id[shared])
  
  by_model <- bind_rows(lapply(results, function(r) {
    totals <- rowsum(
      r$gpp[r$cell[shared], , drop = FALSE] * area[shared],
      group_id[shared]
    )
    id <- as.integer(rownames(totals))
    values <- rep(NA_real_, nrow(groups))
    values[id] <- ifelse(totals[, 1L] > 0, totals[, 2L] / totals[, 1L], NA_real_)
    data.frame(groups, model = r$model, GPP_ratio = values)
  }))
  
  summary <- by_model %>%
    group_by(Climate_class_new, IGBP_new) %>%
    summarise(
      n_models = sum(is.finite(GPP_ratio)),
      GPP_ratio_mean = if (n_models == nrow(models)) mean(GPP_ratio) else NA_real_,
      GPP_ratio_sd = if (n_models == nrow(models)) sd(GPP_ratio) else NA_real_,
      GPP_change_pct_mean = 100 * (GPP_ratio_mean - 1),
      .groups = "drop"
    ) %>%
    arrange(match(Climate_class_new, climate_names), match(IGBP_new, igbp_names))
  
  areas <- numeric(nrow(groups))
  areas[as.integer(rownames(shared_area))] <- shared_area[, 1L] / 1e6
  summary <- left_join(summary, data.frame(groups, shared_area_km2 = areas),
                       by = c("Climate_class_new", "IGBP_new"))
  stopifnot(nrow(summary) == length(climate_names) * length(igbp_names))
  
  # Fill missing projections from the same vegetation class in a proxy climate.
  # Keep the target row's model count and area as diagnostics of direct coverage.
  missing_projection <- !is.finite(summary$GPP_ratio_mean)
  proxy_climate <- case_when(
    missing_projection & summary$IGBP_new == "WET" &
      summary$Climate_class_new %in% c("Mediterranean", "Arid & semi-arid") ~ "Subtropical",
    missing_projection & summary$IGBP_new == "DNF" ~ "Continental"
  )
  fill_rows <- which(!is.na(proxy_climate))
  proxy_rows <- match(
    paste(proxy_climate[fill_rows], summary$IGBP_new[fill_rows]),
    paste(summary$Climate_class_new, summary$IGBP_new)
  )
  stopifnot(!anyNA(proxy_rows), all(is.finite(summary$GPP_ratio_mean[proxy_rows])))
  projection_cols <- c("GPP_ratio_mean", "GPP_ratio_sd", "GPP_change_pct_mean")
  summary[fill_rows, projection_cols] <- summary[proxy_rows, projection_cols]
  summary$GPP_proxy_climate <- proxy_climate

  write.csv(summary, file.path('data', "GPP_change_ssp245_climate_IGBP.csv"),
            row.names = FALSE, na = "")
  summary
})



