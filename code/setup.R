# Paths, constants and helpers shared by the analysis scripts.
# All scripts are run from the repository root, e.g. `Rscript code/04_final_model.R`.

DIR_RAW  <- "data/raw"
DIR_GEO  <- "data/geo"
DIR_TC   <- "data/terraclimate"
DIR_PROC <- "data/processed"
DIR_TAB  <- "results/tables"
DIR_FIG  <- "results/figures"
DIR_FIT  <- "results/models"
for (d in c(DIR_TC, DIR_PROC, DIR_TAB, DIR_FIG, DIR_FIT)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# IBGE mesoregion codes used in the panel (code 0, Fernando de Noronha, is recoded to 5)
MESO <- c("1" = "Sertão", "2" = "São Francisco", "3" = "Agreste", "4" = "Zona da Mata", "5" = "Metropolitan Recife")

# Zero-inflation part of the final model
ZI_F <- ~ water_coverage + sewage_coverage + waste_collection + basic_sanitation_plan + solid_waste_per_1000 + log_pop

read_panel_xlsx <- function() {
  readxl::read_excel(file.path(DIR_RAW, "dataset_dengue.xlsx"), sheet = "panel") %>%
    mutate(region = ifelse(region == 0, 5, region), yyyymm = as.character(yyyymm))
}

read_station_temperature <- function() {
  read.csv(file.path(DIR_RAW, "station_temperature.csv"), fileEncoding = "UTF-8",
           colClasses = c(ibge6 = "numeric", station_name = "character", yyyymm = "character", tmax = "numeric", tmin = "numeric"))
}

# Panel written by 03_prepare_panel.R, with the model variables added to the analytic sample
load_panel <- function() {
  P <- readRDS(file.path(DIR_PROC, "panel.rds"))
  P$ana <- P$ana %>%
    mutate(meso = factor(MESO[as.character(region)], levels = MESO),
           meso_month = interaction(meso, month, drop = TRUE),
           hum10 = tc_humidity / 10, hum10_lag1 = tc_humidity_lag1 / 10,     # per 10 percentage points
           log_pop = log(population))
  P
}

# Mixed model with a population offset (ZINB by default). If the Hessian is not positive definite,
# the model is refitted with the BFGS optimizer and the refit is kept when it converges.
fit_glmm <- function(rhs, data, zi = ZI_F, fam = nbinom2, re = "+ (1 | muni) + (1 | obs)") {
  f <- as.formula(paste("dengue_cases ~", rhs, "+ offset(log(population))", re))
  m <- tryCatch(glmmTMB(f, ziformula = zi, family = fam, data = data), error = function(e) NULL)
  if (!is.null(m) && !isTRUE(m$sdr$pdHess)) {
    m2 <- tryCatch(glmmTMB(f, ziformula = zi, family = fam, data = data,
                           control = glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS"))),
                   error = function(e) NULL)
    if (!is.null(m2) && isTRUE(m2$sdr$pdHess)) m <- m2
  }
  m
}

