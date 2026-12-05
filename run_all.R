# Runs the whole analysis in order, each script in a fresh R session.
# Run from the repository root:  Rscript run_all.R
# A log of each script is written to results/logs/.
scripts <- c("01_climate_gridded.R", "02_station_temperature.R", "03_prepare_panel.R", "04_final_model.R",
             "05_regional_slopes.R", "06_specification_path.R", "07_hurdle_check.R", "08_climate_lags.R",
             "09_seasonality_nonlinearity.R", "10_text_numbers.R", "11_figures_descriptive.R", "12_figures_model.R")
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")
for (s in scripts) {
  t0 <- Sys.time()
  log <- file.path("results/logs", sub("\\.R$", ".log", s))
  rc <- system2(rscript, file.path("code", s), stdout = log, stderr = log)
  cat(sprintf("%-32s %s  %5.0f s\n", s, if (rc == 0) "ok    " else "FAILED", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (rc != 0) stop("see ", log)
}
# versions of the packages used by the scripts
pkgs <- c("glmmTMB", "DHARMa", "car", "dplyr", "tidyr", "readxl", "sf", "spdep", "spData", "terra",
          "ggplot2", "patchwork", "ggrepel", "ggspatial", "scales", "svglite", "ragg")
suppressMessages(invisible(lapply(pkgs, library, character.only = TRUE)))
writeLines(capture.output(sessionInfo()), "results/logs/sessionInfo.txt")
