# Step 3. Analytic panel and sample flow.
#   - precipitation stored as 0 mm while TerraClimate shows at least 5 mm is a missing record and is
#     replaced by the TerraClimate value;
#   - maximum and minimum temperature from 02_station_temperature.R;
#   - lags are built on the complete panel, before any filtering, so a lag is always the previous
#     calendar month of the same municipality;
#   - analytic sample: municipality-months with SNIS sanitation data, CPRH solid-waste data and
#     previous-month precipitation.
# Output: data/processed/panel.rds; results/tables/T_sample_flow.csv, T_included_vs_excluded*.csv,
#         T_included_by_region.csv, T_climate_coverage.csv
suppressMessages({ library(dplyr); library(tidyr); library(sf); library(spdep) })
source("code/setup.R")

raw <- read_panel_xlsx() %>% arrange(municipality, yyyymm)

tc <- read.csv(file.path(DIR_PROC, "climate_terraclimate_municipal.csv")) %>% mutate(yyyymm = as.character(yyyymm))
raw <- raw %>% left_join(tc, by = c("ibge7", "yyyymm")) %>%
  mutate(precip_imputed = precipitation == 0 & tc_precipitation >= 5,
         precipitation_station = precipitation,
         precipitation = ifelse(precip_imputed, tc_precipitation, precipitation))
cat("Precipitation months filled from TerraClimate:", sum(raw$precip_imputed), "in",
    n_distinct(raw$municipality[raw$precip_imputed]), "municipalities\n")

# the temperatures of the original panel are kept as temp_*_panel
st_clean <- read.csv(file.path(DIR_PROC, "station_temperature_clean.csv")) %>% mutate(yyyymm = as.character(yyyymm))
raw <- raw %>% rename(temp_max_panel = temp_max, temp_min_panel = temp_min) %>%
  left_join(st_clean %>% select(ibge7, yyyymm, temp_max = temp_max_clean, temp_min = temp_min_clean,
                                temp_src_max = src_max, temp_src_min = src_min), by = c("ibge7", "yyyymm"))
stopifnot(!any(is.na(raw$temp_max)), !any(is.na(raw$temp_min)))

raw <- raw %>%
  group_by(municipality) %>%
  mutate(t = as.integer(factor(yyyymm, levels = sort(unique(raw$yyyymm)))),
         precipitation_lag1 = dplyr::lag(precipitation, 1),
         precipitation_station_lag1 = dplyr::lag(precipitation_station, 1),
         tc_precipitation_lag1 = dplyr::lag(tc_precipitation, 1),
         tc_humidity_lag1 = dplyr::lag(tc_humidity, 1),
         log_inc_lag1 = log((dplyr::lag(dengue_cases, 1) + 1) / dplyr::lag(population, 1) * 1e5)) %>%
  ungroup()
stopifnot(all(diff(raw$t[raw$municipality == raw$municipality[1]]) == 1))

# ---- neighbours' incidence in the previous month (queen contiguity) ------------------------------
pe <- readRDS(file.path(DIR_GEO, "pe_munis.rds")) %>% mutate(ibge7 = as.numeric(code_muni)) %>% filter(ibge7 %in% raw$ibge7)
nb <- poly2nb(pe, queen = TRUE)
# Fernando de Noronha is an island: linked to its nearest municipality
if (any(card(nb) == 0)) {
  k1 <- knn2nb(knearneigh(st_coordinates(st_centroid(st_geometry(pe))), k = 1))
  for (i in which(card(nb) == 0)) nb[[i]] <- k1[[i]]
}
W <- nb2listw(nb, style = "W", zero.policy = TRUE)
inc_wide <- raw %>% mutate(inc = dengue_cases / population * 1e5) %>%
  select(ibge7, yyyymm, inc) %>% pivot_wider(names_from = yyyymm, values_from = inc)
inc_wide <- inc_wide[match(pe$ibge7, inc_wide$ibge7), ]
lagmat <- apply(as.matrix(inc_wide[, -1]), 2, function(v) lag.listw(W, v, zero.policy = TRUE))
nbinc <- data.frame(ibge7 = pe$ibge7, lagmat, check.names = FALSE) %>%
  pivot_longer(-ibge7, names_to = "yyyymm", values_to = "nb_inc") %>%
  arrange(ibge7, yyyymm) %>% group_by(ibge7) %>%
  mutate(log_nb_inc_lag1 = log(dplyr::lag(nb_inc, 1) + 1)) %>% ungroup() %>% select(-nb_inc)
raw <- raw %>% left_join(nbinc, by = c("ibge7", "yyyymm"))

stations <- unique(read_station_temperature()$ibge6)
raw <- raw %>% mutate(
  station  = ibge6 %in% stations,                                     # municipality has its own station
  month    = factor(mm),
  year     = factor(yyyy),
  pandemic = as.integer(yyyymm >= "202003" & yyyymm <= "202204"),     # COVID-19 public health emergency (ESPIN)
  muni     = factor(municipality),
  obs      = factor(paste(municipality, yyyymm)))

# ---- sample flow -------------------------------------------------------------------------------
snis_ok <- !is.na(raw$water_coverage) & !is.na(raw$basic_sanitation_plan)
waste_ok <- snis_ok & !is.na(raw$solid_waste_per_1000)
raw$in_sample <- waste_ok & !is.na(raw$precipitation_lag1)
flow <- tibble(
  step = c("Full panel (185 municipalities x 42 months)",
           "With SNIS sanitation indicators available",
           "... and CPRH solid-waste data available",
           "... and previous-month precipitation available (analytic sample)"),
  observations = c(nrow(raw), sum(snis_ok), sum(waste_ok), sum(raw$in_sample)),
  municipalities = c(n_distinct(raw$municipality), n_distinct(raw$municipality[snis_ok]),
                     n_distinct(raw$municipality[waste_ok]), n_distinct(raw$municipality[raw$in_sample])))
print(flow); write.csv(flow, file.path(DIR_TAB, "T_sample_flow.csv"), row.names = FALSE)
ana <- raw %>% filter(in_sample)

# ---- included vs excluded municipalities (Table S1) ----------------------------------------------
mun <- raw %>% group_by(municipality, ibge7, region) %>%
  summarise(pop = mean(population), cases = sum(dengue_cases),
            inc100k_month = mean(dengue_cases / population * 1e5),
            zero_share = mean(dengue_cases == 0),
            temp_max = mean(temp_max), precip = mean(precipitation),
            months_in_sample = sum(in_sample), .groups = "drop") %>%
  mutate(included = months_in_sample > 0, region = MESO[as.character(region)])
cmp <- mun %>% group_by(included) %>%
  summarise(municipalities = n(), median_pop = median(pop), mean_inc100k_month = mean(inc100k_month),
            share_zero_months = mean(zero_share), mean_temp_max = mean(temp_max), mean_precip = mean(precip))
write.csv(cmp, file.path(DIR_TAB, "T_included_vs_excluded.csv"), row.names = FALSE)
tests <- c(
  pop_wilcox_p   = wilcox.test(pop ~ included, data = mun)$p.value,
  inc_wilcox_p   = wilcox.test(inc100k_month ~ included, data = mun)$p.value,
  zero_wilcox_p  = wilcox.test(zero_share ~ included, data = mun)$p.value,
  region_chisq_p = suppressWarnings(chisq.test(table(mun$region, mun$included))$p.value))
write.csv(data.frame(test = names(tests), p = tests), file.path(DIR_TAB, "T_included_vs_excluded_tests.csv"), row.names = FALSE)
reg_tab <- as.data.frame.matrix(table(mun$region, mun$included)); names(reg_tab) <- c("excluded", "included")
write.csv(reg_tab, file.path(DIR_TAB, "T_included_by_region.csv"))

clim <- tibble(
  municipalities_with_station_full = n_distinct(raw$municipality[raw$station]),
  municipalities_with_station_sample = n_distinct(ana$municipality[ana$station]),
  share_obs_station_sample = mean(ana$station),
  humidity_equal_10_full = mean(raw$humidity == 10),         # placeholder values in the station humidity series
  humidity_equal_10_sample = mean(ana$humidity == 10))
write.csv(clim, file.path(DIR_TAB, "T_climate_coverage.csv"), row.names = FALSE)

saveRDS(list(raw = raw, ana = ana, mun = mun, W = W, nb = nb, pe = pe), file.path(DIR_PROC, "panel.rds"))
cat("Analytic sample:", nrow(ana), "municipality-months,", n_distinct(ana$municipality), "municipalities,",
    sprintf("%.1f%% zeros\n", 100 * mean(ana$dengue_cases == 0)))
