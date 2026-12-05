# Step 7. Hurdle NB models whose binary part also includes the climate, seasonal and year terms
#   (and a municipality random intercept), compared with the final ZINB and the NB.
# Output: results/tables/T_hurdle_check.csv
suppressMessages({ library(glmmTMB); library(DHARMa); library(dplyr) })
source("code/setup.R")
ana <- load_panel()$ana
set.seed(2026)

X  <- "temp_max + temp_min + precipitation_lag1 + hum10 + meso_month + year"
ZI <- "water_coverage + sewage_coverage + waste_collection + basic_sanitation_plan + solid_waste_per_1000 + log_pop"
specs <- list(
  "ZINB (final)"                                              = list(zi = as.formula(paste("~", ZI)), fam = nbinom2),
  "NB"                                                        = list(zi = ~0, fam = nbinom2),
  "Hurdle NB, zero part = sanitation"                         = list(zi = as.formula(paste("~", ZI)), fam = truncated_nbinom2),
  "Hurdle NB, zero part = sanitation + climate + season + year" = list(zi = as.formula(paste("~", ZI, "+", X)), fam = truncated_nbinom2),
  "Hurdle NB, zero part = all + municipality RE"              = list(zi = as.formula(paste("~", ZI, "+", X, "+ (1 | muni)")),
                                                                     fam = truncated_nbinom2))
res <- list()
for (nm in names(specs)) {
  cat("fitting", nm, "\n")
  m <- fit_glmm(X, data = ana, zi = specs[[nm]]$zi, fam = specs[[nm]]$fam)
  zt <- tryCatch({ r <- simulateResiduals(m, n = 250, plot = FALSE)
    c(zi_ratio = unname(testZeroInflation(r, plot = FALSE)$statistic), zi_p = testZeroInflation(r, plot = FALSE)$p.value,
      disp_p = testDispersion(r, plot = FALSE)$p.value) }, error = function(e) c(zi_ratio = NA, zi_p = NA, disp_p = NA))
  res[[nm]] <- data.frame(model = nm, AIC = AIC(m), BIC = BIC(m), df = attr(logLik(m), "df"),
                          converged = isTRUE(m$sdr$pdHess), t(zt))
}
res <- bind_rows(res) %>% mutate(dAIC = AIC - min(AIC), dBIC = BIC - min(BIC))
print(res, digits = 6)
write.csv(res, file.path(DIR_TAB, "T_hurdle_check.csv"), row.names = FALSE)
