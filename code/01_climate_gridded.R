# Step 1. TerraClimate monthly climate for every municipality of Pernambuco, 2019-2023.
#   TerraClimate (Abatzoglou et al. 2018, Sci Data 5:170191), 1/24 degree. The subsets are downloaded
#   to data/terraclimate/ if they are missing.
#   Relative humidity is derived from vapour pressure and mean temperature (Tetens formula).
#   Also compares the station data of the panel with TerraClimate and lists the precipitation
#   records stored as 0 mm while TerraClimate shows rain.
# Output: data/processed/climate_terraclimate_municipal.csv; results/tables/T_precipitation_zero_audit.csv,
#         T_climate_validation.csv, T_climate_validation_by_station.csv
suppressMessages({ library(terra); library(sf); library(dplyr); library(tidyr); library(readxl) })
source("code/setup.R")

vars  <- c("ppt", "tmax", "tmin", "vap")
years <- 2019:2023
bbox  <- "north=-3.7&west=-41.5&east=-32.3&south=-9.6"    # Pernambuco, including Fernando de Noronha
for (v in vars) for (y in years) {
  f <- file.path(DIR_TC, sprintf("TerraClimate_%s_%d_PE.nc", v, y))
  if (file.exists(f) && file.size(f) > 5e5) next
  url <- sprintf("https://thredds.northwestknowledge.net/thredds/ncss/TERRACLIMATE_ALL/data/TerraClimate_%s_%d.nc?var=%s&%s&temporal=all&accept=netcdf",
                 v, y, v, bbox)
  download.file(url, f, mode = "wb", quiet = TRUE)
  Sys.sleep(1)
}

pe <- readRDS(file.path(DIR_GEO, "pe_munis.rds")) %>% mutate(ibge7 = as.numeric(code_muni))
pv <- vect(st_transform(pe, 4326))

extract_var <- function(v) {
  r <- rast(file.path(DIR_TC, sprintf("TerraClimate_%s_%d_PE.nc", v, years)))
  stopifnot(nlyr(r) == 12 * length(years))
  names(r) <- paste0(rep(years, each = 12), sprintf("%02d", rep(1:12, length(years))))
  # area-weighted mean of the cells that overlap each municipality
  e <- terra::extract(r, pv, fun = mean, weights = TRUE, na.rm = TRUE, ID = FALSE)
  # Fernando de Noronha has no land cell: mean of the cells within 15 km of its centroid
  miss <- which(is.na(e[, 1]))
  if (length(miss)) {
    buf <- buffer(centroids(pv[miss]), 15000)
    e[miss, ] <- terra::extract(r, buf, fun = mean, na.rm = TRUE, ID = FALSE)
  }
  data.frame(ibge7 = pe$ibge7, e, check.names = FALSE) %>%
    pivot_longer(-ibge7, names_to = "yyyymm", values_to = v)
}
tc <- Reduce(function(a, b) full_join(a, b, by = c("ibge7", "yyyymm")), lapply(vars, extract_var))

es <- function(t) 0.6108 * exp(17.27 * t / (t + 237.3))     # saturation vapour pressure, kPa
tc <- tc %>% mutate(rh = pmin(100, 100 * vap / es((tmax + tmin) / 2))) %>%
  rename(tc_precipitation = ppt, tc_temp_max = tmax, tc_temp_min = tmin, tc_vap = vap, tc_humidity = rh)
write.csv(tc, file.path(DIR_PROC, "climate_terraclimate_municipal.csv"), row.names = FALSE)
cat("TerraClimate:", nrow(tc), "municipality-months,", n_distinct(tc$ibge7), "municipalities\n")

# ---- station data of the panel vs TerraClimate --------------------------------------------------
raw <- read_excel(file.path(DIR_RAW, "dataset_dengue.xlsx"), sheet = "panel") %>% mutate(yyyymm = as.character(yyyymm)) %>%
  left_join(tc, by = c("ibge7", "yyyymm"))
raw$station <- raw$ibge6 %in% unique(read_station_temperature()$ibge6)

# precipitation stored as 0 mm while TerraClimate shows at least 5 mm
raw <- raw %>% mutate(zero_flag = precipitation == 0 & tc_precipitation >= 5)
zf <- raw %>% filter(precipitation == 0) %>% group_by(municipality, region) %>%
  summarise(zero_months = n(), flagged = sum(zero_flag), tc_mean_mm = mean(tc_precipitation), .groups = "drop") %>%
  arrange(desc(zero_months))
write.csv(zf, file.path(DIR_TAB, "T_precipitation_zero_audit.csv"), row.names = FALSE)

within_r <- function(d, a, b) {
  d <- group_by(d, municipality) %>% mutate(a = .data[[a]] - mean(.data[[a]]), b = .data[[b]] - mean(.data[[b]]))
  cor(d$a, d$b)
}
compare <- function(d, label, a, b, within = TRUE)
  data.frame(variable = label, pearson = cor(d[[a]], d[[b]]), spearman = cor(d[[a]], d[[b]], method = "spearman"),
             mean_station = mean(d[[a]]), mean_grid = mean(d[[b]]), within_muni_r = if (within) within_r(d, a, b) else NA)
ok <- raw %>% filter(!zero_flag)
val <- bind_rows(compare(ok, "precipitation (mm)", "precipitation", "tc_precipitation"),
                 compare(raw, "maximum temperature (C)", "temp_max", "tc_temp_max"),
                 compare(raw, "minimum temperature (C)", "temp_min", "tc_temp_min"),
                 compare(raw, "relative humidity (%)", "humidity", "tc_humidity", within = FALSE))
val_st <- raw %>% group_by(station) %>%
  summarise(r_temp_max = cor(temp_max, tc_temp_max), r_temp_min = cor(temp_min, tc_temp_min), n = n())
print(val, digits = 3); print(val_st, digits = 3)
write.csv(val, file.path(DIR_TAB, "T_climate_validation.csv"), row.names = FALSE)
write.csv(val_st, file.path(DIR_TAB, "T_climate_validation_by_station.csv"), row.names = FALSE)
