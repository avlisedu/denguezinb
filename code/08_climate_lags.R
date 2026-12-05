# Step 8. Lags of 0-3 months for every climate variable in the final specification (Tables S6-S8).
#   Common sample: months with lags 0-3 of all climate variables (April 2020 to June 2023), so that
#   the AIC is comparable across models.
#   (a) one climate variable moved to lag L, the others as in the final model;
#   (b) lags 0-3 of one variable entered together (lag-specific and cumulative rate ratios);
#   (c) every variable at the lag with the lowest AIC in (a).
# Output: results/tables/T_lags_single.csv, T_lags_distributed.csv, T_lags_best.csv
suppressMessages({ library(glmmTMB); library(dplyr); library(tidyr) })
source("code/setup.R")
P <- load_panel(); raw <- P$raw; ana <- P$ana
set.seed(2026)

VARS <- c(precip = "precipitation", hum = "hum10", tmax = "temp_max", tmin = "temp_min")
FINAL_LAG <- c(precip = 1, hum = 0, tmax = 0, tmin = 0)
K <- c(precip = 10, hum = 1, tmax = 1, tmin = 1)          # per 10 mm, per 10 percentage points, per 1 °C
LAB <- c(precip = "Precipitation (+10 mm)", hum = "Relative humidity (+10 pp)",
         tmax = "Maximum temperature (+1 °C)", tmin = "Minimum temperature (+1 °C)")

lagged <- raw %>% arrange(municipality, yyyymm) %>% mutate(hum10 = tc_humidity / 10) %>%
  group_by(municipality) %>%
  mutate(across(all_of(unname(VARS)), list(L0 = ~ .x, L1 = ~ dplyr::lag(.x, 1), L2 = ~ dplyr::lag(.x, 2),
                                           L3 = ~ dplyr::lag(.x, 3)), .names = "{.col}_{.fn}")) %>%
  ungroup() %>% select(municipality, yyyymm, ends_with(c("_L0", "_L1", "_L2", "_L3")))
d <- ana %>% left_join(lagged, by = c("municipality", "yyyymm"))
lagcols <- grep("_L[0-3]$", names(d), value = TRUE)
d <- d %>% filter(if_all(all_of(lagcols), ~ !is.na(.x)))
stopifnot(all.equal(d$precipitation_L1, d$precipitation_lag1))
cat("Common sample:", nrow(d), "observations,", n_distinct(d$municipality), "municipalities,",
    min(d$yyyymm), "-", max(d$yyyymm), "\n")

fitm <- function(terms) fit_glmm(paste(paste(terms, collapse = " + "), "+ meso_month + year"), data = d)
term <- function(v, L) paste0(VARS[[v]], "_L", L)
lags_of <- function(spec) unlist(lapply(names(spec), function(v) term(v, spec[[v]])))
rr <- function(m, tm, k) {
  s <- summary(m)$coefficients$cond
  b <- s[tm, 1]; se <- s[tm, 2]
  c(rr = exp(k * b), lo = exp(k * (b - 1.96 * se)), hi = exp(k * (b + 1.96 * se)), p = s[tm, 4])
}

m_ref <- fitm(lags_of(FINAL_LAG))      # final lags on the common sample

# (a) single lags
single <- list()
for (v in names(VARS)) for (L in 0:3) {
  spec <- FINAL_LAG; spec[[v]] <- L
  m <- if (L == FINAL_LAG[[v]]) m_ref else fitm(lags_of(spec))
  single[[paste(v, L)]] <- data.frame(var = v, variable = LAB[[v]], lag = L, final = L == FINAL_LAG[[v]],
                                      t(rr(m, term(v, L), K[[v]])), AIC = AIC(m), converged = isTRUE(m$sdr$pdHess))
}
single <- bind_rows(single) %>% group_by(var) %>% mutate(dAIC_within = AIC - min(AIC)) %>% ungroup() %>%
  mutate(dAIC_ref = AIC - AIC(m_ref))
write.csv(single, file.path(DIR_TAB, "T_lags_single.csv"), row.names = FALSE)

# (b) distributed lags 0-3 of one variable, the others as in the final model
dist <- list()
for (v in names(VARS)) {
  others <- lags_of(FINAL_LAG[names(FINAL_LAG) != v])
  tms <- sapply(0:3, function(L) term(v, L))
  m <- fitm(c(tms, others))
  rows <- lapply(0:3, function(L) data.frame(var = v, variable = LAB[[v]], lag = as.character(L), t(rr(m, tms[L + 1], K[[v]]))))
  b <- fixef(m)$cond[tms]; V <- vcov(m)$cond[tms, tms]
  cb <- sum(b); cse <- sqrt(sum(V))
  rows[[5]] <- data.frame(var = v, variable = LAB[[v]], lag = "0-3 cumulative", rr = exp(K[[v]] * cb),
                          lo = exp(K[[v]] * (cb - 1.96 * cse)), hi = exp(K[[v]] * (cb + 1.96 * cse)), p = 2 * pnorm(-abs(cb / cse)))
  dist[[v]] <- bind_rows(rows) %>% mutate(AIC = AIC(m), dAIC_ref = AIC(m) - AIC(m_ref), converged = isTRUE(m$sdr$pdHess),
                                          max_cor_between_lags = max(abs(cor(d[tms])[upper.tri(diag(4))])))
}
write.csv(bind_rows(dist), file.path(DIR_TAB, "T_lags_distributed.csv"), row.names = FALSE)

# (c) every variable at its best single lag
best <- single %>% group_by(var) %>% slice_min(AIC, n = 1) %>% ungroup()
BEST_LAG <- setNames(best$lag, best$var)[names(VARS)]
m_best <- fitm(lags_of(BEST_LAG))
bt <- bind_rows(lapply(names(VARS), function(v)
  data.frame(model = c("Final lags", "Best single lags"), var = v, variable = LAB[[v]], lag = c(FINAL_LAG[[v]], BEST_LAG[[v]]),
             rbind(rr(m_ref, term(v, FINAL_LAG[[v]]), K[[v]]), rr(m_best, term(v, BEST_LAG[[v]]), K[[v]])),
             AIC = c(AIC(m_ref), AIC(m_best)), converged = c(isTRUE(m_ref$sdr$pdHess), isTRUE(m_best$sdr$pdHess)))))
# odds ratio of an excess zero per 10 pp of water coverage
bt$water_or <- NA
bt$water_or[bt$model == "Best single lags"] <- exp(.1 * summary(m_best)$coefficients$zi["water_coverage", 1])
bt$water_or[bt$model == "Final lags"] <- exp(.1 * summary(m_ref)$coefficients$zi["water_coverage", 1])
write.csv(bt %>% mutate(n = nrow(d)), file.path(DIR_TAB, "T_lags_best.csv"), row.names = FALSE)
cat("Best lags:", paste(names(BEST_LAG), BEST_LAG, collapse = ", "), "\n")
