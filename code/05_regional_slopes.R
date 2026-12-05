# Step 5. Mesoregion-specific rate ratios for maximum temperature, humidity and precipitation (Table S4).
#   Without seasonal or year terms, and in the final specification. In the final specification the
#   climate covariates are centred: without centring, the mesoregion x month intercepts are evaluated
#   at Tmax = 0 °C and humidity = 0% and the Hessian is not positive definite. Centring does not
#   change the slopes.
# Output: results/tables/T_final_mesoregion_slopes.csv, T_final_mesoregion_LRT.csv
suppressMessages({ library(glmmTMB); library(dplyr) })
source("code/setup.R")
ana <- load_panel()$ana %>%
  mutate(tmax_c = temp_max - mean(temp_max), tmin_c = temp_min - mean(temp_min),
         hum_c = hum10 - mean(hum10), prec_c = precipitation_lag1 - mean(precipitation_lag1))

m_raw <- fit_glmm("meso + meso:temp_max + meso:hum10 + meso:precipitation_lag1 + temp_min", data = ana)

# final specification: first control setting that gives a positive-definite Hessian
fit_c <- function(rhs, ctrl) glmmTMB(as.formula(paste("dengue_cases ~", rhs, "+ offset(log(population)) + (1 | muni) + (1 | obs)")),
                                     ziformula = ZI_F, family = nbinom2, data = ana, control = ctrl)
try_fit <- function(rhs) {
  ctrls <- list(glmmTMBControl(), glmmTMBControl(optCtrl = list(iter.max = 1e4, eval.max = 1e4)),
                glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS")))
  for (cc in ctrls) { m <- tryCatch(fit_c(rhs, cc), error = function(e) NULL); if (!is.null(m) && isTRUE(m$sdr$pdHess)) return(m) }
  m
}
m_com <- try_fit("tmax_c + tmin_c + prec_c + hum_c + meso_month + year")
m_reg <- try_fit("meso:tmax_c + meso:hum_c + meso:prec_c + tmin_c + meso_month + year")
lr <- data.frame(model = c("common slopes", "mesoregion-specific slopes (Tmax, humidity, precipitation)"),
                 logLik = c(logLik(m_com), logLik(m_reg)), df = c(attr(logLik(m_com), "df"), attr(logLik(m_reg), "df")),
                 AIC = c(AIC(m_com), AIC(m_reg)))
lr$chisq <- c(NA, 2 * diff(lr$logLik)); lr$p <- c(NA, pchisq(lr$chisq[2], diff(lr$df), lower.tail = FALSE))
print(lr); write.csv(lr, file.path(DIR_TAB, "T_final_mesoregion_LRT.csv"), row.names = FALSE)

slopes <- function(m, lab) {
  s <- summary(m)$coefficients$cond
  data.frame(term = rownames(s), est = s[, 1], se = s[, 2], p = s[, 4]) %>% filter(grepl("^meso[^_].*:", term)) %>%
    mutate(meso = sub("meso(.*):.*", "\\1", term), var = sub(".*:", "", term),
           var = recode(var, tmax_c = "temp_max", hum_c = "hum10", prec_c = "precipitation_lag1"),
           k = ifelse(var == "precipitation_lag1", 10, 1),
           rr = exp(k * est), lo = exp(k * (est - 1.96 * se)), hi = exp(k * (est + 1.96 * se)), model = lab,
           converged = isTRUE(m$sdr$pdHess))
}
reg <- bind_rows(slopes(m_raw, "No seasonal or year terms"), slopes(m_reg, "Final specification"))
print(reg %>% select(model, var, meso, rr, lo, hi, p, converged), digits = 3, row.names = FALSE)
write.csv(reg, file.path(DIR_TAB, "T_final_mesoregion_slopes.csv"), row.names = FALSE)
