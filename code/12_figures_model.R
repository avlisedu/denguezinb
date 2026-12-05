# Step 12. Figures from the fitted models: climate rate ratios from the original to the final
#   specification and mesoregion-specific rate ratios (Fig. 6); maps of the mesoregion rate ratios,
#   the municipal random effect and the probability of an excess zero (Fig. 7).
#   Needs results/models/fit_final.rds and the tables written by 05 and 06.
# Output: results/figures/Fig6, Fig7 (svg, png, tiff); results/tables/T_municipal_estimates.csv
suppressMessages({ library(dplyr); library(tidyr); library(sf); library(ggplot2); library(patchwork)
  library(ggspatial); library(scales); library(glmmTMB) })
source("code/setup.R"); source("code/style.R")
P <- load_panel(); raw <- P$raw; ana <- P$ana
sf_use_s2(FALSE)
m_fin <- readRDS(file.path(DIR_FIT, "fit_final.rds"))$m_fin
stopifnot(nobs(m_fin) == nrow(ana))

# ---- mesoregion-specific rate ratios (05_regional_slopes.R) ------------------------------------
MOD_COL <- c("No seasonal or year terms" = "#a39e97", "Final specification" = "#e2558e")
VAR_LAB <- c(temp_max = "Maximum temperature (+1 °C)", hum10 = "Relative humidity (+10 pp)",
             precipitation_lag1 = "Precipitation, t−1 (+10 mm)")
reg <- read.csv(file.path(DIR_TAB, "T_final_mesoregion_slopes.csv")) %>%
  mutate(meso = factor(meso, levels = rev(MESO_ORDER)), var = factor(var, levels = names(VAR_LAB), labels = VAR_LAB),
         model = factor(model, levels = names(MOD_COL)))

nice_log_breaks <- function(lim) {
  r <- max(lim) / min(lim)
  cand <- if (r > 4) c(.1, .25, .5, 1, 2, 4, 10) else if (r > 1.3) c(.6, .7, .8, .9, 1, 1.1, 1.25, 1.5, 2, 2.5, 3) else
    if (r > 1.18) c(.8, .85, .9, .95, 1, 1.05, 1.1, 1.15, 1.2) else c(.95, .975, 1, 1.025, 1.05, 1.075, 1.1)
  b <- cand[cand >= min(lim) * .999 & cand <= max(lim) * 1.001]
  if (length(b) > 5) b <- b[seq(1, length(b), by = 2)]
  b
}

# ================= Fig. 6 From the original to the final specification; mesoregion rate ratios ==
SPEC_LAB <- c("1. Original covariates, no seasonal terms" = "Original model",
              "2. + relative humidity, no seasonal terms" = "Original + humidity",
              "3. Original covariates + mesoregion x month" = "Original + seasonal terms",
              "4. + year" = "Seasonal terms + year",
              "5. + relative humidity (final model)" = "Final model")
SPEC_COL <- c("No seasonal terms" = "#a39e97", "Seasonal terms" = "#2b9fd9", "Final model" = "#e2558e")
TERM_LAB <- c(temp_max = "Maximum temperature (+1 °C)", temp_min = "Minimum temperature (+1 °C)",
              precipitation_lag1 = "Precipitation, t−1 (+10 mm)", hum10 = "Relative humidity (+10 pp)")
path <- read.csv(file.path(DIR_TAB, "T_final_spec_path.csv")) %>%
  mutate(spec_lab = factor(SPEC_LAB[spec], levels = rev(SPEC_LAB)),
         grp = ifelse(grepl("^5", spec), "Final model", ifelse(grepl("^[12]", spec), "No seasonal terms", "Seasonal terms")),
         grp = factor(grp, levels = names(SPEC_COL)),
         var = factor(TERM_LAB[term], levels = TERM_LAB))
f6a <- ggplot(path, aes(ratio, spec_lab, colour = grp)) +
  geom_vline(xintercept = 1, colour = INK2, linewidth = .35) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = .7, orientation = "y") +
  geom_point(size = 2.1) +
  facet_wrap(~ var, ncol = 2, scales = "free_x") +
  scale_colour_manual(values = SPEC_COL, name = NULL) +
  scale_x_log10(breaks = nice_log_breaks, labels = function(x) format(x, drop0trailing = TRUE)) +
  labs(x = "Rate ratio (95% CI)", y = NULL, title = ttl("a", "Climate rate ratios from the original to the final model")) +
  theme_ijbm(8) +
  theme(strip.text = element_text(face = "bold", size = 7.5), panel.grid.major.y = element_blank(), legend.position = "bottom",
        legend.box.spacing = unit(1, "mm"), axis.text.y = element_text(colour = INK, size = 7.5),
        panel.spacing.x = unit(6, "mm"), panel.spacing.y = unit(3, "mm"))
# state-wide (pooled) estimates of the final model, drawn as a reference in each panel of b
pooled <- path %>% filter(grepl("^5", spec), term %in% names(VAR_LAB)) %>%
  mutate(var = factor(VAR_LAB[term], levels = levels(reg$var)))
f6b <- ggplot(reg, aes(rr, meso, colour = model)) +
  geom_vline(xintercept = 1, colour = INK2, linewidth = .35) +
  geom_vline(data = pooled, aes(xintercept = ratio), colour = "#e2558e", linewidth = .4, linetype = "22") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = .6, orientation = "y",
                position = position_dodge(width = .6)) +
  geom_point(aes(shape = model), size = 1.9, fill = "white", stroke = .65, position = position_dodge(width = .6)) +
  facet_wrap(~ var, scales = "free_x") +
  scale_colour_manual(values = MOD_COL, name = NULL) +
  scale_shape_manual(values = c("No seasonal or year terms" = 21, "Final specification" = 16), name = NULL) +
  scale_x_log10(breaks = nice_log_breaks, labels = function(x) format(x, drop0trailing = TRUE)) +
  labs(x = "Rate ratio (95% CI)", y = NULL, title = ttl("b", "Mesoregion-specific rate ratios")) + theme_ijbm(8) +
  theme(strip.text = element_text(face = "bold", size = 7.5), panel.grid.major.y = element_blank(), legend.position = "bottom",
        legend.box.spacing = unit(1, "mm"), axis.text.y = element_text(colour = INK, size = 7.5), panel.spacing.x = unit(4, "mm"))
fig6 <- f6a / f6b + plot_layout(heights = c(1.45, 1))
save_fig(fig6, "Fig6_specification_and_regional_effects", h_mm = 172)

# ================= Fig. 7 Maps of regional and municipal estimates ===========================
pe <- readRDS(file.path(DIR_GEO, "pe_munis.rds")) %>% mutate(ibge7 = as.numeric(code_muni))
reg_of <- raw %>% distinct(ibge7, region) %>% mutate(meso = factor(MESO[as.character(region)], levels = MESO_ORDER))
pe_main <- pe %>% left_join(reg_of, by = "ibge7") %>% filter(!grepl("Noronha", name_muni))
dissolve <- function(x) x %>% st_transform(31985) %>% st_buffer(150) %>% summarise(.groups = "drop") %>%
  st_buffer(-150) %>% st_transform(4326) %>% suppressMessages() %>% suppressWarnings()
meso_main <- pe_main %>% group_by(meso) %>% dissolve(); state <- dissolve(pe_main)
bb <- st_bbox(pe_main)
coord_pe_wide <- coord_sf(xlim = c(bb[1] - .05, -33.55), ylim = c(bb[2] - .05, bb[4] + .05), expand = FALSE, datum = NA)
bounds <- list(geom_sf(data = meso_main, fill = NA, colour = "#4d4d4d", linewidth = .3),
               geom_sf(data = state, fill = NA, colour = "#2b2b2b", linewidth = .4))
leg_bar <- function() guide_colourbar(title.position = "top", barwidth = unit(50, "mm"), barheight = unit(2.4, "mm"))
map_theme <- theme(legend.position = "bottom", legend.box.spacing = unit(0, "mm"), legend.title = element_text(size = 7.5),
                   legend.text = element_text(size = 7))

rs <- reg %>% filter(model == "Final specification") %>% mutate(meso = as.character(meso),
  sig = ifelse(lo > 1 | hi < 1, "*", ""), lab = sprintf("%.2f%s", rr, sig))
lab_pts <- tibble::tribble(~meso, ~x, ~y, ~x0, ~y0, "São Francisco", -40.2, -8.95, NA, NA, "Sertão", -38.6, -7.85, NA, NA,
                           "Agreste", -36.55, -8.55, NA, NA, "Zona da Mata", -34.45, -7.5, -35.08, -7.55,
                           "Metropolitan Recife", -34.45, -8.3, -34.98, -8.15)
div_scale <- function(name, lim) scale_fill_gradientn(colours = DIV, limits = lim, trans = "log", name = name,
  breaks = nice_log_breaks(lim), labels = function(x) format(x, drop0trailing = TRUE), guide = leg_bar())
sym_lim <- function(x) { m <- max(abs(log(range(x, na.rm = TRUE)))); exp(c(-m, m)) }
map_meso <- function(v, title, name) {
  r <- rs %>% filter(var == v)
  d <- meso_main %>% mutate(meso = as.character(meso)) %>% left_join(r, by = "meso")
  lp <- lab_pts %>% left_join(r %>% select(meso, lab), by = "meso")
  ggplot() + geom_sf(data = d, aes(fill = rr), colour = NA) + bounds +
    geom_segment(data = lp %>% filter(!is.na(x0)), aes(x = x - .05, xend = x0, y = y, yend = y0), colour = INK2, linewidth = .25) +
    halo_text(lp %>% filter(is.na(x0)), aes(x, y, label = lab), size = 7.5, face = "bold", r = .16) +
    geom_text(data = lp %>% filter(!is.na(x0)), aes(x, y, label = lab), family = FAM, size = 7.5 / .pt, fontface = "bold",
              colour = INK, hjust = 0) +
    div_scale(name, sym_lim(r$rr)) + coord_pe_wide + theme_map() + labs(title = title) + map_theme
}
f7a <- map_meso(VAR_LAB[["hum10"]], ttl("a", "Relative humidity"), "Rate ratio per +10 percentage points")
f7b <- map_meso(VAR_LAB[["temp_max"]], ttl("b", "Maximum temperature"), "Rate ratio per +1 °C")

re <- ranef(m_fin)$cond$muni %>% tibble::rownames_to_column("municipality") %>% rename(u = `(Intercept)`) %>%
  left_join(ana %>% distinct(municipality, ibge7), by = "municipality")
ana$pz <- predict(m_fin, type = "zprob")
pz <- ana %>% group_by(ibge7) %>% summarise(pz = mean(pz))
pe_main <- pe_main %>% left_join(re %>% select(ibge7, u), by = "ibge7") %>% left_join(pz, by = "ibge7")
lim_u <- sym_lim(exp(pe_main$u))
coord_pe_low <- coord_sf(xlim = c(bb[1] - .05, -33.55), ylim = c(bb[2] - .22, bb[4] + .05), expand = FALSE, datum = NA)
key_excl <- list(
  annotate("rect", xmin = -36.62, xmax = -36.47, ymin = -9.66, ymax = -9.56, fill = EXCL, colour = "#9d968c", linewidth = .2),
  annotate("text", x = -36.41, y = -9.61, label = "Not in the analytic sample", family = FAM, size = 6.5 / .pt, colour = INK2,
           hjust = 0))
f7c <- ggplot() + geom_sf(data = pe_main, fill = EXCL, colour = "white", linewidth = .08) +
  geom_sf(data = pe_main %>% filter(!is.na(u)), aes(fill = exp(u)), colour = "white", linewidth = .08) + bounds + key_excl +
  div_scale("Incidence relative to an average municipality", lim_u) + coord_pe_low + theme_map() +
  labs(title = ttl("c", "Municipal random effect")) + map_theme + theme(legend.box.spacing = unit(2.2, "mm"))
f7d <- ggplot() + geom_sf(data = pe_main, fill = EXCL, colour = "white", linewidth = .08) +
  geom_sf(data = pe_main %>% filter(!is.na(pz)), aes(fill = pz), colour = "white", linewidth = .08) + bounds + key_excl +
  scale_fill_gradientn(colours = RAMP_PZ, name = "Mean predicted probability", labels = percent_format(1),
                       limits = c(0, NA), guide = leg_bar()) +
  coord_pe_low + theme_map() + labs(title = ttl("d", "Probability of an excess (structural) zero")) + map_theme + theme(legend.box.spacing = unit(2.2, "mm"))
fig7 <- (f7a | f7b) / (f7c | f7d)
save_fig(fig7, "Fig7_regional_estimates_maps", h_mm = 96)
write.csv(pe_main %>% st_drop_geometry() %>% filter(!is.na(u)) %>% select(name_muni, meso, u, pz),
          file.path(DIR_TAB, "T_municipal_estimates.csv"), row.names = FALSE)
