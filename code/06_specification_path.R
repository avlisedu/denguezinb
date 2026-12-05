# Step 6. Climate rate ratios from the original to the final specification, one step at a time
#   (Table S5, Fig. 6a), and the zero part with and without log(population).
#   All models: ZINB with the final zero part and municipality and observation random intercepts.
# Output: results/tables/T_final_spec_path.csv, T_final_zero_part_logpop.csv
suppressMessages({ library(glmmTMB); library(dplyr) })
source("code/setup.R")
ana <- load_panel()$ana

S <- c("1. Original covariates, no seasonal terms"   = "temp_max + temp_min + precipitation_lag1",
       "2. + relative humidity, no seasonal terms"   = "temp_max + temp_min + precipitation_lag1 + hum10",
       "3. Original covariates + mesoregion x month" = "temp_max + temp_min + precipitation_lag1 + meso_month",
       "4. + year"                                   = "temp_max + temp_min + precipitation_lag1 + meso_month + year",
       "5. + relative humidity (final model)"        = "temp_max + temp_min + precipitation_lag1 + hum10 + meso_month + year")
k <- c(temp_max = 1, temp_min = 1, precipitation_lag1 = 10, hum10 = 1)
res <- list()
for (nm in names(S)) {
  m <- fit_glmm(S[[nm]], data = ana); s <- summary(m)$coefficients$cond; v <- intersect(names(k), rownames(s))
  res[[nm]] <- data.frame(spec = nm, term = v, estimate = s[v, 1], se = s[v, 2], p = s[v, 4], AIC = AIC(m),
                          converged = isTRUE(m$sdr$pdHess))
}
path <- bind_rows(res) %>% mutate(mult = k[term], ratio = exp(mult * estimate), lo = exp(mult * (estimate - 1.96 * se)),
                                  hi = exp(mult * (estimate + 1.96 * se)))
print(path %>% mutate(ci = sprintf("%.3f (%.3f-%.3f)", ratio, lo, hi)) %>% select(spec, term, ci, p, AIC), row.names = FALSE)
write.csv(path, file.path(DIR_TAB, "T_final_spec_path.csv"), row.names = FALSE)

zi_tab <- function(m, lab) { s <- summary(m)$coefficients$zi
  data.frame(model = lab, term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4]) }
m0 <- fit_glmm(S[[5]], data = ana, zi = update(ZI_F, ~ . - log_pop))
m1 <- fit_glmm(S[[5]], data = ana)
zz <- bind_rows(zi_tab(m1, "with log(population)"), zi_tab(m0, "without log(population)")) %>%
  mutate(mult = case_when(term %in% c("water_coverage", "sewage_coverage", "waste_collection") ~ .1, term == "log_pop" ~ log(2), TRUE ~ 1),
         or = exp(mult * estimate), lo = exp(mult * (estimate - 1.96 * se)), hi = exp(mult * (estimate + 1.96 * se)))
write.csv(zz, file.path(DIR_TAB, "T_final_zero_part_logpop.csv"), row.names = FALSE)
