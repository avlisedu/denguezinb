# Step 4. Final model, model comparison, residual diagnostics and sensitivity analyses.
#   Final model (ZINB, glmmTMB):
#     count part: Tmax + Tmin + precipitation (t-1) + relative humidity + mesoregion x calendar month
#                 + year + offset(log population); random intercepts for municipality and observation
#     zero part : water, sewage and waste-collection coverage, sanitation plan, solid waste, log population
# Output: results/tables/T_final_coefficients.csv, T_final_fit.csv, T_final_zprob_water_IQR.csv,
#         T_final_VIF.csv, T_final_model_comparison.csv, T_final_LRT_ZINB_vs_NB.csv,
#         T_final_diagnostics.csv, T_final_sensitivity.csv; results/models/fit_final.rds
suppressMessages({ library(glmmTMB); library(DHARMa); library(dplyr); library(sf); library(spdep) })
source("code/setup.R")
P <- load_panel(); ana <- P$ana
set.seed(2026)

X_CL <- "temp_max + temp_min + precipitation_lag1 + hum10"
X_SE <- "meso_month + year"
RE1  <- "+ (1 | muni)"
fitm <- function(rhs, ...) fit_glmm(rhs, data = ana, ...)

# ---- 1. final model ----------------------------------------------------------------------------
m_fin <- fitm(paste(X_CL, "+", X_SE))
s_zi <- summary(m_fin)$coefficients$zi
if (!isTRUE(m_fin$sdr$pdHess) || !is.finite(s_zi["basic_sanitation_plan", 2]) || s_zi["basic_sanitation_plan", 2] >= 10) {
  # quasi-separation of the sanitation-plan indicator in the zero part
  cat("Sanitation plan not identifiable in the zero part: removed\n")
  ZI_F <- update(ZI_F, ~ . - basic_sanitation_plan)
  m_fin <- fitm(paste(X_CL, "+", X_SE))
}
print(summary(m_fin))
mult <- c(temp_max = 1, temp_min = 1, precipitation_lag1 = 10, hum10 = 1, water_coverage = .1, sewage_coverage = .1,
          waste_collection = .1, basic_sanitation_plan = 1, solid_waste_per_1000 = 1, log_pop = log(2), "(Intercept)" = 1)
unit <- c(temp_max = "+1 °C", temp_min = "+1 °C", precipitation_lag1 = "+10 mm", hum10 = "+10 percentage points",
          water_coverage = "+10 percentage points", sewage_coverage = "+10 percentage points",
          waste_collection = "+10 percentage points", basic_sanitation_plan = "has plan vs none",
          solid_waste_per_1000 = "+1 t per 1,000 inhabitants", log_pop = "doubling of population", "(Intercept)" = "")
s <- summary(m_fin)$coefficients
fin_tab <- bind_rows(data.frame(component = "count", term = rownames(s$cond), s$cond, check.names = FALSE),
                     data.frame(component = "zero-inflation", term = rownames(s$zi), s$zi, check.names = FALSE)) %>%
  rename(estimate = Estimate, se = `Std. Error`, z = `z value`, p = `Pr(>|z|)`) %>%
  filter(!grepl("^meso_month|^year", term)) %>%
  mutate(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se, k = mult[term], unit = unit[term],
         ratio = exp(k * estimate), ratio_lo = exp(k * lo), ratio_hi = exp(k * hi), model = "final")
write.csv(fin_tab, file.path(DIR_TAB, "T_final_coefficients.csv"), row.names = FALSE)
vc <- VarCorr(m_fin)$cond
fit_stats <- data.frame(stat = c("n", "AIC", "BIC", "logLik", "theta (NB2 dispersion)", "var municipality", "var observation",
                                 "seasonal terms (mesoregion x month)", "year terms"),
                        value = c(nobs(m_fin), AIC(m_fin), BIC(m_fin), as.numeric(logLik(m_fin)), sigma(m_fin),
                                  vc$muni[1], vc$obs[1], nlevels(ana$meso_month) - 1, nlevels(ana$year) - 1))
write.csv(fit_stats, file.path(DIR_TAB, "T_final_fit.csv"), row.names = FALSE)

# probability of a structural zero at the quartiles of water coverage (other zero-part covariates at their medians)
nd <- ana[rep(1, 2), ]; nd$water_coverage <- quantile(ana$water_coverage, c(.25, .75))
for (v in c("waste_collection", "sewage_coverage", "solid_waste_per_1000", "log_pop")) nd[[v]] <- median(ana[[v]])
nd$basic_sanitation_plan <- 0
zq <- data.frame(water_coverage = nd$water_coverage, p_structural_zero = predict(m_fin, newdata = nd, type = "zprob", re.form = NA))
write.csv(zq, file.path(DIR_TAB, "T_final_zprob_water_IQR.csv"), row.names = FALSE)

vif <- car::vif(lm(dengue_cases ~ temp_max + temp_min + precipitation_lag1 + tc_humidity + waste_collection + sewage_coverage +
                     water_coverage + basic_sanitation_plan + solid_waste_per_1000 + log_pop, data = ana))
write.csv(data.frame(variable = names(vif), VIF = round(vif, 2)), file.path(DIR_TAB, "T_final_VIF.csv"), row.names = FALSE)

# ---- 2. model comparison (Table 2) ---------------------------------------------------------------
specs <- list("Poisson" = list(fam = poisson, zi = ~0), "Negative binomial" = list(fam = nbinom2, zi = ~0),
              "ZIP" = list(fam = poisson, zi = ZI_F), "ZINB" = list(fam = nbinom2, zi = ZI_F),
              "Hurdle NB" = list(fam = truncated_nbinom2, zi = ZI_F), "ZINB, intercept-only zero part" = list(fam = nbinom2, zi = ~1))
RE2 <- "+ (1 | muni) + (1 | obs)"
comp <- list(); mods <- list()
for (re in c(RE1, RE2)) for (nm in names(specs)) {
  key <- paste(nm, ifelse(re == RE2, "municipality + observation RE", "municipality RE"), sep = " | ")
  cat("fitting", key, "\n")
  m <- if (nm == "ZINB" && re == RE2) m_fin else fitm(paste(X_CL, "+", X_SE), re = re, zi = specs[[nm]]$zi, fam = specs[[nm]]$fam)
  mods[[key]] <- m
  # simulated zeros and DHARMa tests
  zt <- tryCatch({ r <- simulateResiduals(m, n = 250, plot = FALSE); sims0 <- colSums(r$simulatedResponse == 0)
    c(exp_zeros = mean(sims0), zi_ratio = unname(testZeroInflation(r, plot = FALSE)$statistic),
      zi_p = testZeroInflation(r, plot = FALSE)$p.value, disp_p = testDispersion(r, plot = FALSE)$p.value) },
    error = function(e) c(exp_zeros = NA, zi_ratio = NA, zi_p = NA, disp_p = NA))
  comp[[key]] <- data.frame(model = nm, random_effects = sub(".* \\| ", "", key),
                            AIC = if (is.null(m)) NA else AIC(m), BIC = if (is.null(m)) NA else BIC(m),
                            logLik = if (is.null(m)) NA else as.numeric(logLik(m)), df = if (is.null(m)) NA else attr(logLik(m), "df"),
                            converged = !is.null(m) && isTRUE(m$sdr$pdHess), t(zt))
}
comp <- bind_rows(comp) %>% mutate(obs_zeros = sum(ana$dengue_cases == 0), dAIC = AIC - min(AIC, na.rm = TRUE), dBIC = BIC - min(BIC, na.rm = TRUE))
print(comp, digits = 4); write.csv(comp, file.path(DIR_TAB, "T_final_model_comparison.csv"), row.names = FALSE)
m_nb <- mods[["Negative binomial | municipality + observation RE"]]
lrt <- data.frame(chisq = 2 * (as.numeric(logLik(m_fin)) - as.numeric(logLik(m_nb))),
                  df = attr(logLik(m_fin), "df") - attr(logLik(m_nb), "df"))
lrt$p <- pchisq(lrt$chisq, lrt$df, lower.tail = FALSE)
write.csv(lrt, file.path(DIR_TAB, "T_final_LRT_ZINB_vs_NB.csv"), row.names = FALSE)

# ---- 3. residual diagnostics -----------------------------------------------------------------------
cent <- P$pe %>% filter(ibge7 %in% ana$ibge7) %>% st_centroid() %>% suppressWarnings()
lev <- levels(droplevels(ana$muni))
xy <- st_coordinates(cent)[match(lev, ana$municipality[match(cent$ibge7, ana$ibge7)]), ]
diag_fun <- function(m, label) {
  r <- simulateResiduals(m, n = 500, plot = FALSE)
  q <- qnorm(pmin(pmax(residuals(r), 1e-4), 1 - 1e-4))
  # lag-1 autocorrelation of the residuals within each municipality
  ac <- data.frame(muni = ana$muni, t = ana$t, q = q) %>% arrange(muni, t) %>% group_by(muni) %>%
    summarise(rho1 = if (n() > 5) cor(q[-1], q[-n()]) else NA_real_, .groups = "drop")
  # Moran's I of the municipal mean residuals: inverse distance and 5 nearest neighbours
  st <- testSpatialAutocorrelation(recalculateResiduals(r, group = ana$muni), x = xy[, 1], y = xy[, 2], plot = FALSE)
  mi <- moran.test(tapply(q, droplevels(ana$muni), mean), nb2listw(knn2nb(knearneigh(xy, k = 5)), style = "W"))
  data.frame(model = label, dispersion_p = testDispersion(r, plot = FALSE)$p.value,
             zero_inflation_ratio = unname(testZeroInflation(r, plot = FALSE)$statistic),
             zero_inflation_p = testZeroInflation(r, plot = FALSE)$p.value,
             median_lag1_acf = median(ac$rho1, na.rm = TRUE), moran_invdist = unname(st$statistic["observed"]), p_invdist = st$p.value,
             moran_5nn = unname(mi$estimate[1]), p_5nn = mi$p.value)
}
# spatio-temporal autoregressive term: own and neighbours' incidence in the previous month
m_st <- fitm(paste(X_CL, "+", X_SE, "+ log_inc_lag1 + log_nb_inc_lag1"))
if (is.null(m_st) || !isTRUE(m_st$sdr$pdHess)) m_st <- fitm(paste(X_CL, "+", X_SE, "+ log_inc_lag1 + log_nb_inc_lag1"), re = RE1)
dg <- bind_rows(diag_fun(m_fin, "Final model"), diag_fun(m_st, "Final + own and neighbours' incidence t-1"))
print(dg, digits = 3); write.csv(dg, file.path(DIR_TAB, "T_final_diagnostics.csv"), row.names = FALSE)

# ---- 4. sensitivity analyses (Table S3) -------------------------------------------------------------
terms_s <- c("temp_max", "temp_min", "precipitation_lag1", "hum10", "hum10_lag1")
grab <- function(m, label) {
  if (is.null(m)) return(data.frame(spec = label, converged = FALSE))
  s <- summary(m)$coefficients; k <- intersect(terms_s, rownames(s$cond))
  bind_rows(data.frame(spec = label, part = "count", term = k, estimate = s$cond[k, 1], se = s$cond[k, 2], p = s$cond[k, 4]),
            data.frame(spec = label, part = "zero", term = "water_coverage", estimate = s$zi["water_coverage", 1],
                       se = s$zi["water_coverage", 2], p = s$zi["water_coverage", 4])) %>%
    mutate(AIC = AIC(m), n = nobs(m), converged = isTRUE(m$sdr$pdHess))
}
p99 <- quantile(ana$dengue_cases / ana$population, .99)
fit_on <- function(data, ...) fit_glmm(paste(X_CL, "+", X_SE), data = data, ...)
S <- list(
  "Final model" = function() m_fin,
  "Without year effects" = function() fitm(paste(X_CL, "+ meso_month")),
  "State-wide calendar month + year" = function() fitm(paste(X_CL, "+ month + year")),
  "No seasonal or year terms" = function() fitm(X_CL),
  "Without humidity" = function() fitm(paste("temp_max + temp_min + precipitation_lag1 +", X_SE)),
  "Humidity at t-1" = function() fitm(paste("temp_max + temp_min + precipitation_lag1 + hum10_lag1 +", X_SE)),
  "TerraClimate temperature and precipitation" = function()
    fit_on(ana %>% mutate(temp_max = tc_temp_max, temp_min = tc_temp_min, precipitation_lag1 = tc_precipitation_lag1)),
  "Station precipitation as recorded (missing as 0)" = function() fit_on(ana %>% mutate(precipitation_lag1 = precipitation_station_lag1)),
  "+ COVID-19 emergency indicator" = function() fitm(paste(X_CL, "+", X_SE, "+ pandemic")),
  # outside the emergency the sanitation plan is quasi-separated in the zero part and is removed;
  # the zero-part estimates of this model are not identifiable and are not reported
  "Post-emergency months only" = function()
    fit_glmm(paste(X_CL, "+ meso_month"), data = ana %>% filter(pandemic == 0) %>% droplevels(), re = RE1,
             zi = update(ZI_F, ~ . - basic_sanitation_plan)),
  "+ own and neighbours' incidence t-1" = function() m_st,
  "Excluding Recife" = function() fit_on(ana %>% filter(municipality != "Recife") %>% droplevels()),
  "Municipalities with own temperature station" = function() fit_on(ana %>% filter(station) %>% droplevels()),
  "Excluding top 1% incidence" = function() fit_on(ana %>% filter(dengue_cases / population <= p99) %>% droplevels()),
  "Zero part without log(population)" = function() fitm(paste(X_CL, "+", X_SE), zi = update(ZI_F, ~ . - log_pop)))
sens <- bind_rows(lapply(names(S), function(k) { cat("sensitivity:", k, "\n"); grab(S[[k]](), k) })) %>%
  mutate(k = ifelse(term == "precipitation_lag1", 10, ifelse(term == "water_coverage", .1, 1)),
         ratio = exp(k * estimate), lo = exp(k * (estimate - 1.96 * se)), hi = exp(k * (estimate + 1.96 * se)))
write.csv(sens, file.path(DIR_TAB, "T_final_sensitivity.csv"), row.names = FALSE)

saveRDS(list(m_fin = m_fin, m_st = m_st, ZI_F = ZI_F), file.path(DIR_FIT, "fit_final.rds"))
