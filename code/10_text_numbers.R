# Step 10. Numbers quoted in the manuscript that are not in another table: station coverage,
#   incidence by year, seasonal peaks, NB rate ratios, year effects, excess zeros, municipal
#   random effects and zero months by water-coverage tercile.
# Output: results/tables/T_text_numbers.csv
suppressMessages({ library(glmmTMB); library(dplyr) }); options(width = 200)
source("code/setup.R")
P <- load_panel(); raw <- P$raw; ana <- P$ana
m_fin <- readRDS(file.path(DIR_FIT, "fit_final.rds"))$m_fin
res <- list()
add <- function(section, quantity, value, digits = 2) {
  res[[length(res) + 1]] <<- data.frame(section = section, quantity = quantity, value = round(value, digits))
}

# ---- 2.2 data ----------------------------------------------------------------------------------
add("2.2", "share of analytic municipality-months with a valid own-station Tmax record", mean(ana$temp_src_max == "station"), 3)
add("2.2", "share of analytic municipality-months with a valid own-station Tmin record", mean(ana$temp_src_min == "station"), 3)
add("2.2", "r, station-based vs TerraClimate Tmax (full panel, after quality control)", cor(raw$temp_max, raw$tc_temp_max), 3)
add("2.2", "r, station-based vs TerraClimate Tmin (full panel, after quality control)", cor(raw$temp_min, raw$tc_temp_min), 3)
add("2.2", "relative humidity, mean (analytic sample, %)", mean(ana$tc_humidity), 1)
add("2.2", "relative humidity, minimum (analytic sample, %)", min(ana$tc_humidity), 1)
add("2.2", "relative humidity, maximum (analytic sample, %)", max(ana$tc_humidity), 1)

# ---- 3.1 incidence (full panel, as in Figs. 3 and 4) ----------------------------------------------
add("3.1", "confirmed cases, analytic sample", sum(ana$dengue_cases), 0)
add("3.1", "zero municipality-months, analytic sample", sum(ana$dengue_cases == 0), 0)
add("3.1", "confirmed cases in Recife, 2021", sum(raw$dengue_cases[raw$municipality == "Recife" & raw$yyyy == 2021]), 0)
inc_y <- raw %>% group_by(ibge7, yyyy) %>% summarise(c = sum(dengue_cases), p = mean(population), .groups = "drop")
for (y in sort(unique(inc_y$yyyy))) {
  d <- inc_y[inc_y$yyyy == y, ]
  add("3.1", paste("state incidence per 100,000,", y), sum(d$c) / sum(d$p) * 1e5, 1)
  add("3.1", paste("median municipal incidence per 100,000,", y), median(d$c / d$p * 1e5), 1)
  add("3.1", paste("municipalities with at least one case,", y), sum(d$c > 0), 0)
}
# seasonal profile of Fig. 5: monthly means by mesoregion and year, averaged over years (full panel)
mon <- raw %>% mutate(meso = MESO[as.character(region)]) %>% group_by(meso, yyyy, mm) %>%
  summarise(inc = sum(dengue_cases) / sum(population) * 1e5, rain = mean(precipitation), hum = mean(tc_humidity),
            tmax = mean(temp_max), .groups = "drop") %>%
  group_by(meso, mm) %>% summarise(across(c(inc, rain, hum, tmax), mean), .groups = "drop")
for (m in MESO) {
  d <- mon[mon$meso == m, ]
  add("3.1", paste0("peak month of incidence, ", m), as.numeric(d$mm[which.max(d$inc)]), 0)
  add("3.1", paste0("peak month of relative humidity, ", m), as.numeric(d$mm[which.max(d$hum)]), 0)
  add("3.1", paste0("peak month of precipitation, ", m), as.numeric(d$mm[which.max(d$rain)]), 0)
  add("3.1", paste0("peak month of maximum temperature, ", m), as.numeric(d$mm[which.max(d$tmax)]), 0)
  add("3.1", paste0("lowest monthly mean relative humidity (%), ", m), min(d$hum), 0)
  add("3.1", paste0("highest monthly mean relative humidity (%), ", m), max(d$hum), 0)
}
add("3.1", "r, monthly Tmax vs relative humidity (analytic sample)", cor(ana$temp_max, ana$tc_humidity), 2)
add("3.1", "r, precipitation t-1 vs relative humidity (analytic sample)", cor(ana$precipitation_lag1, ana$tc_humidity), 2)

# ---- 3.2 NB with the same count part and random effects -------------------------------------------
m_nb <- glmmTMB(update(formula(m_fin), . ~ .), ziformula = ~0, family = nbinom2, data = ana)
if (!isTRUE(m_nb$sdr$pdHess)) warning("NB: Hessian not positive definite")
cf <- summary(m_nb)$coefficients$cond
for (v in c("hum10", "temp_max", "temp_min")) {
  e <- cf[v, 1]; s <- cf[v, 2]
  add("3.2", paste("NB rate ratio,", v), exp(e)); add("3.2", paste("NB rate ratio, lower 95% limit,", v), exp(e - 1.96 * s))
  add("3.2", paste("NB rate ratio, upper 95% limit,", v), exp(e + 1.96 * s))
}

# ---- 3.3 final model: year effects -----------------------------------------------------------------
cc <- summary(m_fin)$coefficients$cond
for (v in grep("^year", rownames(cc), value = TRUE)) {
  add("3.3", paste("final model rate ratio,", v, "vs 2020"), exp(cc[v, 1]))
  add("3.3", paste("final model rate ratio, lower 95% limit,", v), exp(cc[v, 1] - 1.96 * cc[v, 2]))
  add("3.3", paste("final model rate ratio, upper 95% limit,", v), exp(cc[v, 1] + 1.96 * cc[v, 2]))
}

# ---- 3.4 to 4: excess zeros and municipal effects ---------------------------------------------------
add("3.4", "mean predicted probability of an excess zero (analytic sample)", mean(predict(m_fin, type = "zprob")), 3)
add("3.4", "share of zero municipality-months (analytic sample)", mean(ana$dengue_cases == 0), 3)
u <- ranef(m_fin)$cond$muni[, 1]
add("3.6", "ratio of highest to lowest municipal random effect, exp(u)", max(exp(u)) / min(exp(u)), 0)
add("4", "median monthly maximum temperature, analytic sample (°C)", median(ana$temp_max), 2)
sdw <- ana %>% group_by(municipality, mm) %>% summarise(s = sd(tc_humidity), .groups = "drop")
add("4", "mean SD of relative humidity within municipality and calendar month (pp)", mean(sdw$s, na.rm = TRUE), 1)
# zero months by terciles of municipal mean water coverage and municipal mean population
mw <- ana %>% group_by(municipality) %>% summarise(w = mean(water_coverage), pop = mean(population), .groups = "drop") %>%
  mutate(t_water = ntile(w, 3), t_pop = ntile(pop, 3))
a2 <- ana %>% left_join(mw %>% select(municipality, t_water, t_pop), by = "municipality")
zt <- a2 %>% group_by(t_water) %>% summarise(z = mean(dengue_cases == 0))
for (k in 1:3) add("4", paste("share of zero months, water coverage tercile", k, "(municipal terciles)"), zt$z[k], 3)
zs <- a2 %>% filter(t_pop == 1) %>% group_by(t_water) %>% summarise(z = mean(dengue_cases == 0))
for (k in 1:3) add("4", paste("share of zero months, smallest population tercile, water tercile", k), zs$z[k], 3)

tab <- bind_rows(res)
print(tab, row.names = FALSE)
write.csv(tab, file.path(DIR_TAB, "T_text_numbers.csv"), row.names = FALSE)
