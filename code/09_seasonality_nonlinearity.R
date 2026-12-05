# Step 9. Seasonal profile of incidence and climate by mesoregion (Section 3.1) and spline tests for
#   humidity and maximum temperature (Section 3.5).
#   The spline tests use TerraClimate climate, mesoregion x calendar month terms and the zero part
#   without log(population), as reported in the manuscript.
# Output: results/tables/T_seasonal_profile.csv, T_seasonal_correlations.csv, T_nonlinear_humidity_tmax_seasonal.csv
suppressMessages({ library(glmmTMB); library(dplyr); library(splines) })
source("code/setup.R")
ana <- load_panel()$ana

# ---- seasonal profile: means by mesoregion and calendar month (analytic sample) -------------------
prof <- ana %>% group_by(meso, month) %>%
  summarise(temp_max = mean(temp_max), precipitation = mean(precipitation),
            inc100k = sum(dengue_cases) / sum(population) * 1e5, .groups = "drop")
write.csv(prof, file.path(DIR_TAB, "T_seasonal_profile.csv"), row.names = FALSE)
cors <- prof %>% group_by(meso) %>%
  summarise(cor_tmax_inc = cor(temp_max, inc100k), cor_prec_inc = cor(precipitation, inc100k),
            peak_inc_month = month[which.max(inc100k)], peak_tmax_month = month[which.max(temp_max)],
            peak_prec_month = month[which.max(precipitation)])
print(cors); write.csv(cors, file.path(DIR_TAB, "T_seasonal_correlations.csv"), row.names = FALSE)

# ---- natural cubic splines (3 df) vs linear terms -------------------------------------------------
ZI_0 <- ~ waste_collection + sewage_coverage + water_coverage + basic_sanitation_plan + solid_waste_per_1000
m_lin <- fit_glmm("tc_temp_max + tc_temp_min + tc_precipitation_lag1 + hum10 + meso_month", data = ana, zi = ZI_0)
m_ns  <- fit_glmm("tc_temp_max + tc_temp_min + tc_precipitation_lag1 + ns(hum10, df = 3) + meso_month", data = ana, zi = ZI_0)
m_nsT <- fit_glmm("ns(tc_temp_max, df = 3) + tc_temp_min + tc_precipitation_lag1 + hum10 + meso_month", data = ana, zi = ZI_0)
nl <- data.frame(model = c("linear", "spline humidity", "spline Tmax"), AIC = c(AIC(m_lin), AIC(m_ns), AIC(m_nsT)),
                 LRT_p = c(NA, pchisq(2 * (logLik(m_ns) - logLik(m_lin)), 2, lower.tail = FALSE),
                           pchisq(2 * (logLik(m_nsT) - logLik(m_lin)), 2, lower.tail = FALSE)))
print(nl); write.csv(nl, file.path(DIR_TAB, "T_nonlinear_humidity_tmax_seasonal.csv"), row.names = FALSE)
