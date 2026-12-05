# Step 2. Municipal monthly maximum and minimum temperature from the APAC/INMET station records.
#   Source: monthly highest and lowest temperatures in the APAC monthly bulletins
#   (data/raw/station_temperature.csv).
#   Quality control: each station-month is compared with TerraClimate for the same municipality-month.
#   Residual = (station - TerraClimate) - the station's median difference (pooled median when the
#   station has fewer than 12 months). Values with a modified z-score |residual| / (1.4826 MAD) > 3.5
#   (Iglewicz & Hoaglin 1993) are set to missing.
#   Municipal series: own station (median if more than one) -> median of the valid stations of the
#   mesoregion in the same month -> TerraClimate plus the median station-TerraClimate difference
#   of the mesoregion (months with no valid station in the mesoregion).
# Output: data/processed/station_temperature_clean.csv; results/tables/T_station_qc_flags.csv
suppressMessages({ library(dplyr); library(tidyr) })
source("code/setup.R")
Z_MAX <- 3.5; MIN_MONTHS <- 12

pan <- read_panel_xlsx() %>% mutate(meso = MESO[as.character(region)])
munis <- pan %>% distinct(ibge6, ibge7, meso)
tc <- read.csv(file.path(DIR_PROC, "climate_terraclimate_municipal.csv")) %>% mutate(yyyymm = as.character(yyyymm))

st <- read_station_temperature() %>%
  filter(yyyymm >= min(tc$yyyymm), yyyymm <= max(pan$yyyymm)) %>%
  left_join(munis, by = "ibge6") %>%
  left_join(tc %>% select(ibge7, yyyymm, tc_temp_max, tc_temp_min), by = c("ibge7", "yyyymm"))
stopifnot(!any(is.na(st$meso)), !any(is.na(st$tc_temp_max)))

# ---- quality control -------------------------------------------------------------------------
zscore <- function(d, station) {
  centre <- ave(d, station, FUN = function(v) median(v, na.rm = TRUE))
  few <- ave(!is.na(d), station, FUN = sum) < MIN_MONTHS
  centre[few] <- median(d, na.rm = TRUE)
  r <- d - centre
  r / (1.4826 * mad(r, na.rm = TRUE))
}
st <- st %>% mutate(z_max = zscore(tmax - tc_temp_max, ibge6), z_min = zscore(tmin - tc_temp_min, ibge6),
                    bad_max = !is.na(z_max) & abs(z_max) > Z_MAX, bad_min = !is.na(z_min) & abs(z_min) > Z_MAX,
                    tmax_ok = ifelse(bad_max, NA, tmax), tmin_ok = ifelse(bad_min, NA, tmin))
flags <- st %>% filter(bad_max | bad_min) %>%
  transmute(station = station_name, mesoregion = meso, yyyymm, tmax, tc_temp_max = round(tc_temp_max, 1), z_max = round(z_max, 1),
            tmin, tc_temp_min = round(tc_temp_min, 1), z_min = round(z_min, 1),
            removed = paste0(ifelse(bad_max, "Tmax", ""), ifelse(bad_max & bad_min, "+", ""), ifelse(bad_min, "Tmin", "")))
write.csv(flags, file.path(DIR_TAB, "T_station_qc_flags.csv"), row.names = FALSE)
cat("Station-months:", nrow(st), "| stations:", n_distinct(st$ibge6), "| removed: Tmax", sum(st$bad_max), "Tmin", sum(st$bad_min), "\n")

# ---- municipal series ----------------------------------------------------------------------------
own <- st %>% group_by(ibge7, yyyymm) %>%
  summarise(own_max = median(tmax_ok, na.rm = TRUE), own_min = median(tmin_ok, na.rm = TRUE), .groups = "drop") %>%
  mutate(across(c(own_max, own_min), ~ ifelse(is.finite(.x), .x, NA)))
mes <- st %>% group_by(meso, yyyymm) %>%
  summarise(meso_max = median(tmax_ok, na.rm = TRUE), meso_min = median(tmin_ok, na.rm = TRUE), .groups = "drop") %>%
  mutate(across(c(meso_max, meso_min), ~ ifelse(is.finite(.x), .x, NA)))
off <- st %>% group_by(meso) %>%
  summarise(off_max = median(tmax_ok - tc_temp_max, na.rm = TRUE), off_min = median(tmin_ok - tc_temp_min, na.rm = TRUE))
cl <- pan %>% select(ibge7, yyyymm, meso) %>%
  left_join(own, by = c("ibge7", "yyyymm")) %>% left_join(mes, by = c("meso", "yyyymm")) %>%
  left_join(tc %>% select(ibge7, yyyymm, tc_temp_max, tc_temp_min), by = c("ibge7", "yyyymm")) %>% left_join(off, by = "meso") %>%
  mutate(temp_max_clean = coalesce(own_max, meso_max, tc_temp_max + off_max),
         temp_min_clean = coalesce(own_min, meso_min, tc_temp_min + off_min),
         src_max = ifelse(!is.na(own_max), "station", ifelse(!is.na(meso_max), "mesoregion median", "TerraClimate + offset")),
         src_min = ifelse(!is.na(own_min), "station", ifelse(!is.na(meso_min), "mesoregion median", "TerraClimate + offset")))
stopifnot(!any(is.na(cl$temp_max_clean)), !any(is.na(cl$temp_min_clean)))
print(table(cl$src_max))
write.csv(cl %>% select(ibge7, yyyymm, temp_max_clean, temp_min_clean, src_max, src_min),
          file.path(DIR_PROC, "station_temperature_clean.csv"), row.names = FALSE)
