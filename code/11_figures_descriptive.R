# Step 11. Descriptive and methods figures: study area (Fig. 1), workflow (Fig. 2), annual incidence
#   maps (Fig. 3), monthly incidence by mesoregion (Fig. 4) and seasonal cycle (Fig. 5).
#   Optional arguments select figures, e.g. `Rscript code/11_figures_descriptive.R fig1 fig3`.
# Output: results/figures/Fig1-Fig5 (svg, png, tiff); results/tables/Fig3_summary.csv
suppressMessages({ library(dplyr); library(tidyr); library(sf); library(ggplot2); library(patchwork)
  library(ggspatial); library(scales); library(grid) })
source("code/setup.R"); source("code/style.R")
P <- load_panel(); raw <- P$raw; ana <- P$ana
sf_use_s2(FALSE)
FIGS <- commandArgs(trailingOnly = TRUE); want <- function(k) !length(FIGS) || k %in% FIGS

# ---- geometry: mesoregions dissolved from the municipalities ------------------------------------
pe <- readRDS(file.path(DIR_GEO, "pe_munis.rds")) %>% mutate(ibge7 = as.numeric(code_muni))
br <- readRDS(file.path(DIR_GEO, "br_states.rds")) %>% st_transform(4326)
reg_of <- raw %>% distinct(ibge7, region) %>% mutate(meso = factor(MESO[as.character(region)], levels = MESO_ORDER))
pe <- pe %>% left_join(reg_of, by = "ibge7")
pe_main <- pe %>% filter(!grepl("Noronha", name_muni))            # Fernando de Noronha (island, ~350 km offshore) not drawn
# dissolve in a metric CRS with a 150 m closing buffer: removes slivers between municipal polygons
dissolve <- function(x) x %>% st_transform(31985) %>% st_buffer(150) %>% summarise(.groups = "drop") %>%
  st_buffer(-150) %>% st_transform(4326) %>% suppressMessages() %>% suppressWarnings()
meso_main <- pe_main %>% group_by(meso) %>% dissolve()
state <- dissolve(pe_main)
bb <- st_bbox(pe_main)
# neighbouring states (land under Pernambuco too, so that no sea shows through boundary mismatches)
win <- st_bbox(c(xmin = -42.5, xmax = -32.5, ymin = -10.5, ymax = -6.3), crs = 4326)
land <- br %>% st_crop(win) %>% suppressWarnings() %>% suppressMessages()
layer_context <- function() geom_sf(data = land, fill = LAND, colour = "#d8d2c8", linewidth = .25)
sea <- theme(panel.background = element_rect(fill = OCEAN, colour = NA), panel.border = element_rect(fill = NA, colour = AXIS, linewidth = .3))
# width/height of a lon-lat window as drawn by coord_sf
asp_ll <- function(xl, yl) diff(xl) * cos(mean(yl) * pi / 180) / diff(yl)
coord_pe <- coord_sf(xlim = c(bb[1] - .06, bb[3] + .1), ylim = c(bb[2] - .08, bb[4] + .07), expand = FALSE, datum = NA)
layer_bounds <- function(lw_meso = .3) list(
  geom_sf(data = meso_main, fill = NA, colour = "#4d4d4d", linewidth = lw_meso),
  geom_sf(data = state, fill = NA, colour = "#2b2b2b", linewidth = lw_meso + .1))
scale_bar <- function(cex = .55, loc = "bl", px = 1.5, py = 1.5) annotation_scale(location = loc, width_hint = .14, text_family = FAM,
  text_cex = cex, text_col = INK2, height = unit(1, "mm"), line_width = .25, line_col = INK2, bar_cols = c(INK2, "white"),
  pad_x = unit(px, "mm"), pad_y = unit(py, "mm"))
north <- function(h = 7, loc = "tl", px = 1.5, py = 1.5) annotation_north_arrow(location = loc, height = unit(h, "mm"),
  width = unit(h * .62, "mm"), pad_x = unit(px, "mm"), pad_y = unit(py, "mm"),
  style = north_arrow_orienteering(text_size = 6, text_family = FAM, line_width = .4, line_col = INK2, fill = c("white", INK2),
                                   text_col = INK2))

# ================= Fig. 1 Study area ==========================================================
in_sample <- unique(ana$ibge7)
pe_main <- pe_main %>% mutate(group = factor(ifelse(ibge7 %in% in_sample, as.character(meso), "Excluded"),
                                             levels = c(MESO_ORDER, "Excluded")))
clim <- raw %>% filter(yyyy %in% 2020:2022) %>% group_by(ibge7, yyyy) %>%
  summarise(r = sum(precipitation), t = mean(temp_max), .groups = "drop") %>%
  group_by(ibge7) %>% summarise(rain = mean(r), tmax = mean(t))
pe_main <- pe_main %>% left_join(clim, by = "ibge7")

if (want("fig1")) {
  # ---- a: Brazil and South America, SIRGAS 2000 / Brazil Polyconic (equal shape across the country)
  PRJ <- 5880
  sa <- spData::world %>% st_transform(4326) %>%
    filter(continent == "South America" | name_long %in% c("France", "Panama", "Costa Rica")) %>%
    st_crop(st_bbox(c(xmin = -95, xmax = -20, ymin = -60, ymax = 15), crs = 4326)) %>% suppressWarnings() %>% suppressMessages()
  sa_p <- st_transform(sa, PRJ); br_p <- st_transform(br, PRJ)
  ne_p <- br_p %>% filter(name_region == "Nordeste"); pe_p <- br_p %>% filter(abbrev_state == "PE")
  brazil_p <- br_p %>% summarise() %>% suppressMessages()
  pt <- function(x, y) st_coordinates(st_transform(st_sfc(st_point(c(x, y)), crs = 4326), PRJ))
  bbp <- st_bbox(brazil_p)
  xl <- c(bbp["xmin"] - 2.2e5, bbp["xmax"] + 2.0e6); yl <- c(bbp["ymin"] - 2.5e5, bbp["ymax"] + 2.5e5)
  pe_c <- st_coordinates(st_point_on_surface(pe_p)) %>% suppressWarnings()
  lab_pe <- c(bbp["xmax"] + 1.4e5, pe_c[2])
  p_br <- pt(-52.5, -11.5); p_oc <- pt(-27.5, -21); p_ne <- pt(-43.4, -6.4)
  f1a <- ggplot() +
    geom_sf(data = sa_p, fill = "#e4dfd7", colour = "#ffffff", linewidth = .2) +
    geom_sf(data = br_p, fill = "#f8f3ea", colour = "#ffffff", linewidth = .18) +
    geom_sf(data = ne_p, fill = "#f2e0c6", colour = "#ffffff", linewidth = .18) +
    geom_sf(data = brazil_p, fill = NA, colour = "#8c8378", linewidth = .3) +
    geom_sf(data = pe_p, fill = "#e2558e", colour = "#a8325f", linewidth = .3) +
    annotate("text", x = p_br[1], y = p_br[2], label = "BRAZIL", family = FAM, size = 7.5 / .pt, colour = "#6f675d", fontface = "bold") +
    annotate("text", x = p_ne[1], y = p_ne[2], label = "Northeast", family = FAM, size = 6 / .pt, colour = "#9b7a4e", fontface = "italic") +
    annotate("text", x = p_oc[1], y = p_oc[2], label = "Atlantic\nOcean", family = FAM, size = 6.5 / .pt, colour = OCEAN_TXT,
             fontface = "italic", lineheight = .9) +
    annotate("segment", x = pe_c[1] + 1.2e5, xend = lab_pe[1] - 3e4, y = pe_c[2], yend = lab_pe[2], colour = INK2, linewidth = .25) +
    annotate("text", x = lab_pe[1], y = lab_pe[2], label = "Pernambuco", family = FAM, size = 6.5 / .pt, colour = INK, hjust = 0,
             fontface = "bold") +
    coord_sf(crs = PRJ, xlim = xl, ylim = yl, expand = FALSE, datum = NA) + theme_map() + labs(title = ttl("a", "Location")) +
    theme(panel.border = element_rect(fill = NA, colour = AXIS, linewidth = .3), panel.background = element_rect(fill = OCEAN, colour = NA))

  # ---- b: mesoregions and municipalities of the analytic sample
  recife <- st_point_on_surface(pe_main %>% filter(name_muni == "Recife")) %>% suppressWarnings()
  rc <- st_coordinates(recife)
  lab_in <- tibble::tribble(~lab, ~x, ~y,
    "São Francisco", -39.85, -9.02, "Sertão", -39.0, -7.86, "Agreste", -36.45, -8.62)
  lab_out <- tibble::tribble(~lab, ~x, ~y, ~x0, ~y0, ~face,
    "Zona da Mata", -34.55, -7.42, -35.02, -7.52, "bold",
    "Recife", -34.55, -7.92, rc[1] + .03, rc[2], "plain",
    "Metropolitan\nRecife", -34.55, -8.38, -34.98, -8.28, "bold")
  xl_b <- c(bb[1] - .1, -33.2); yl_b <- c(bb[2] - .25, bb[4] + .2)
  neigh <- tibble::tribble(~lab, ~x, ~y,
    "CEARÁ", -39.6, -7.21, "PARAÍBA", -36.9, -7.21, "BAHIA", -38.9, -9.62, "ALAGOAS", -36.75, -9.6)
  f1b <- ggplot() + layer_context() +
    geom_sf(data = pe_main, aes(fill = group), colour = "white", linewidth = .12) + layer_bounds(.35) +
    geom_text(data = neigh, aes(x, y, label = lab), family = FAM, size = 5.5 / .pt, colour = STATE_TXT, fontface = "italic") +
    annotate("text", x = -33.95, y = -8.9, label = "Atlantic Ocean", family = FAM, size = 6.5 / .pt, colour = OCEAN_TXT,
             fontface = "italic") +
    halo_text(lab_in, aes(x, y, label = lab), size = 7.5, face = "bold") +
    geom_segment(data = lab_out, aes(x = x - .04, xend = x0, y = y, yend = y0), colour = INK2, linewidth = .25) +
    geom_sf(data = recife, shape = 21, fill = "white", colour = INK, size = 1.4, stroke = .5) +
    geom_text(data = lab_out, aes(x, y, label = lab, fontface = face), family = FAM, size = 7 / .pt, colour = INK, hjust = 0,
              lineheight = .9) +
    annotate("rect", xmin = -35.72, xmax = -35.57, ymin = -9.52, ymax = -9.42, fill = EXCL, colour = "#9d968c", linewidth = .2) +
    annotate("text", x = -35.51, y = -9.47, label = "Not in the analytic sample\n(no sanitation data)", family = FAM,
             size = 6 / .pt, colour = INK2, hjust = 0, lineheight = .9) +
    scale_fill_manual(values = c(MESO_FILL, Excluded = EXCL), guide = "none") +
    scale_bar(loc = "bl", px = 2, py = 2) + north(loc = "tl", px = 2, py = 2) +
    coord_sf(xlim = xl_b, ylim = yl_b, expand = FALSE, datum = NA) +
    theme_map() + labs(title = ttl("b", "Mesoregions and municipalities in the analytic sample")) + sea

  # ---- c, d: climate (binned colour scales)
  map_cont <- function(var, cols, title, unit_lab, breaks) {
    ggplot() + layer_context() +
      geom_sf(data = pe_main, aes(fill = .data[[var]]), colour = "white", linewidth = .1) + layer_bounds(.3) +
      scale_fill_stepsn(colours = cols, breaks = breaks, limits = range(c(breaks, pe_main[[var]]), na.rm = TRUE), name = unit_lab,
                        guide = guide_coloursteps(title.position = "left", title.vjust = .9, barwidth = unit(52, "mm"),
                                                  barheight = unit(2.4, "mm"), show.limits = FALSE, even.steps = TRUE)) +
      coord_pe + theme_map() + labs(title = title) +
      sea + theme(legend.position = "bottom", legend.box.spacing = unit(1, "mm"), legend.title = element_text(margin = margin(r = 4)))
  }
  f1c <- map_cont("rain", RAMP_RAIN, ttl("c", "Mean annual precipitation, 2020–2022"), "mm", c(600, 800, 1000, 1250, 1500, 2000))
  f1d <- map_cont("tmax", RAMP_TEMP, ttl("d", "Mean monthly maximum temperature, 2020–2022"), "°C", c(32, 33, 34, 35, 36))
  # widths proportional to the panel aspect ratios, so that a and b have the same height (no letterboxing)
  asp_a <- unname(diff(xl) / diff(yl)); asp_b <- asp_ll(xl_b, yl_b)
  asp_c <- asp_ll(c(bb[1] - .06, bb[3] + .1), c(bb[2] - .08, bb[4] + .07))
  h_top <- (168 - 4) / (asp_a + asp_b); h_bot <- (168 - 6) / 2 / asp_c
  cat(sprintf("Fig. 1 panel heights: top %.1f mm, bottom %.1f mm\n", h_top, h_bot))
  fig1 <- ((f1a | f1b) + plot_layout(widths = c(asp_a, asp_b))) / (f1c | f1d) +
    plot_layout(heights = c(h_top, h_bot))
  save_fig(fig1, "Fig1_study_area", h_mm = round(h_top + h_bot + 27))
}

# ================= Fig. 2 Study workflow (methods) ============================================
fmt <- function(x) format(x, big.mark = ",")
s1 <- nrow(raw); snis <- !is.na(raw$water_coverage) & !is.na(raw$basic_sanitation_plan)
qcf <- read.csv(file.path(DIR_TAB, "T_station_qc_flags.csv")); n_qc <- sum(grepl("Tmax", qcf$removed)) + sum(grepl("Tmin", qcf$removed))
s2 <- sum(snis); s3 <- sum(snis & !is.na(raw$solid_waste_per_1000)); s4 <- nrow(ana); z4 <- mean(ana$dengue_cases == 0)
n_imp <- sum(raw$precip_imputed); m_imp <- n_distinct(raw$municipality[raw$precip_imputed])
mv <- lm(dengue_cases ~ temp_max + temp_min + precipitation_lag1 + tc_humidity + waste_collection + sewage_coverage +
           water_coverage + basic_sanitation_plan + solid_waste_per_1000 + log(population), data = ana)   # final-model covariates
vif <- car::vif(mv)
n_nosnis <- raw %>% mutate(ok = snis) %>% group_by(municipality) %>% summarise(k = sum(ok)) %>% filter(k == 0) %>% nrow()
n_out <- n_distinct(raw$municipality) - n_distinct(ana$municipality)
stopifnot(n_nosnis == n_out)                                       # every excluded municipality lacks an SNIS report

WF_H <- 148
draw_workflow <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, 174), yscale = c(0, WF_H), width = unit(174, "mm"), height = unit(WF_H, "mm")))
  N <- function(v) unit(v, "native")
  LH <- function(size) size * 1.25 / 72.27 * 25.4                              # line height (mm), set explicitly
  rbox <- function(x, y, w, h, fill, border = NA, lwd = .75, r = 1.4) grid.roundrect(N(x), N(y), N(w), N(h), r = unit(r, "mm"),
    just = c("left", "top"), gp = gpar(fill = fill, col = border, lwd = lwd))
  # multi-line text drawn line by line, so that spacing is identical on every device
  txt <- function(label, x, y, size = 6.6, face = "plain", col = INK, just = c("left", "top")) {
    ln <- strsplit(label, "\n")[[1]]
    for (i in seq_along(ln)) grid.text(ln[i], N(x), N(y - (i - 1) * LH(size)), just = just,
                                       gp = gpar(fontfamily = FAM, fontsize = size, fontface = face, col = col))
  }
  # one item per element (an element may span several lines); items are separated by space only
  items <- function(v, x, y, size = 6.6, gap = 1.15) {
    for (it in v) { txt(it, x, y, size = size, col = "#2b2b2b"); y <- y - LH(size) * lengths(strsplit(it, "\n")) - gap }
    invisible(y)
  }
  HEAD <- 5.4
  card <- function(x, y, w, h, title, body = NULL, k, tint = FALSE) {
    rbox(x, y, w, h, fill = if (tint) S_FILL2[k] else "white")
    rbox(x, y, w, HEAD, fill = S_HEAD[k])
    grid.rect(N(x), N(y - HEAD / 2), N(w), N(HEAD / 2), just = c("left", "top"), gp = gpar(fill = S_HEAD[k], col = NA))
    rbox(x, y, w, h, fill = NA, border = S_DEEP[k])
    txt(title, x + 1.8, y - 1.3, size = 7.2, face = "bold")
    if (!is.null(body)) items(body, x + 1.8, y - HEAD - 1.5)
  }
  LINE <- "#6b6b6b"
  seg <- function(x0, y0, x1, y1) grid.segments(N(x0), N(y0), N(x1), N(y1), gp = gpar(col = LINE, lwd = 1.1, lineend = "butt"))
  arr <- function(x0, y0, x1, y1) grid.segments(N(x0), N(y0), N(x1), N(y1), gp = gpar(col = LINE, fill = LINE, lwd = 1.1),
    arrow = arrow(length = unit(1.6, "mm"), angle = 24, type = "closed"))
  stage <- function(y, h, k, name) {
    rbox(1, y, 25, h, fill = S_FILL[k], r = 2)
    txt(as.character(k), 3.3, y - 1.7, size = 15, face = "bold", col = S_DEEP[k])
    txt(name, 3.3, y - 9.6, size = 7.3, face = "bold")
  }
  X0 <- 29; W <- 144; GH <- 4.5; GV <- 8; E <- .15                  # left edge, width, gaps; E: arrow tip clearance

  # ---- 1 data sources: four cards merging into the panel
  y1 <- WF_H - 1; h1 <- 25
  stage(y1, h1, 1, "Data sources")
  w1 <- (W - 3 * GH) / 4; x1 <- X0 + (0:3) * (w1 + GH)
  card(x1[1], y1, w1, h1, "Dengue and population",
       c("Confirmed cases per\nmunicipality and month\n(SINAN/DATASUS)", "Population (IBGE),\nused as offset"), 1)
  card(x1[2], y1, w1, h1, "Climate",
       c("APAC stations: Tmax,\nTmin, precipitation", "TerraClimate (~4 km):\nrelative humidity, checks\nand gap filling"), 1)
  card(x1[3], y1, w1, h1, "Sanitation",
       c("SNIS: water supply, sewage\nand waste collection\ncoverage, sanitation plan", "CPRH: solid waste\nper 1,000 inhabitants"), 1)
  card(x1[4], y1, w1, h1, "Geography",
       c("IBGE: 185 municipalities\nin 5 mesoregions", "Municipal boundaries and\nneighbourhood structure"), 1)

  # ---- 2 panel construction and quality control (left to right)
  y2 <- y1 - h1 - GV; h2 <- 33
  stage(y2, h2, 2, "Panel and\nquality control")
  w2 <- c(26, 44, 34); w2 <- c(w2, W - sum(w2) - 3 * GH); x2 <- X0 + c(0, cumsum(w2[1:3] + GH))
  card(x2[1], y2, w2[1], h2, "Full panel",
       c("185 municipalities\nand 42 months", "Jan 2020 to Jun 2023", sprintf("n = %s", fmt(s1))), 2)
  card(x2[2], y2, w2[2], h2, "Climate data checks",
       c(sprintf("%d rain-gauge months stored as\n0 mm replaced by TerraClimate", n_imp),
         sprintf("%d implausible station temperatures\nremoved; months without a valid\nstation: mesoregion median", n_qc),
         "Station humidity discarded;\nTerraClimate humidity used"), 2)
  card(x2[3], y2, w2[3], h2, "Sanitation data",
       c("Available for\n107 municipalities", sprintf("n = %s", fmt(s3)),
         sprintf("Excluded: %d municipalities\nwithout SNIS report\n(n = %s)", n_out, fmt(s1 - s3))), 2)
  card(x2[4], y2, w2[4], h2, "Analytic sample",
       c("107 municipalities", sprintf("n = %s", fmt(s4)), sprintf("%.1f%% zero counts", 100 * z4),
         "First month lost to\nthe rainfall lag", sprintf("All VIF ≤ %.2f", max(vif))), 2, tint = TRUE)
  for (i in 1:3) arr(x2[i] + w2[i] + E, y2 - h2 / 2, x2[i + 1] - E, y2 - h2 / 2)
  # merge connector 1 -> 2: stubs from every source to a bus, one arrow into the full panel
  yb <- y1 - h1 - GV / 2; xc1 <- x1 + w1 / 2; xin <- x2[1] + w2[1] / 2
  for (xc in xc1) seg(xc, y1 - h1, xc, yb)
  seg(min(c(xc1, xin)), yb, max(xc1), yb)
  arr(xin, yb, xin, y2 + E)

  # ---- 3 model selection (right to left: comparison, then the selected model)
  y3 <- y2 - h2 - GV; h3 <- 35
  stage(y3, h3, 3, "Model\nselection")
  wm <- 46; wz <- W - wm - GH; xm <- X0 + W - wm
  card(xm, y3, wm, h3, "Model comparison",
       c("Poisson, NB, ZIP, ZINB and\nhurdle NB, with and without\nrandom effects", "Compared by AIC, BIC and\nlikelihood-ratio tests",
         "Lowest AIC: ZINB with\nrandom effects"), 3)
  card(X0, y3, wz, h3, "Final model: zero-inflated negative binomial (ZINB)", NULL, 3, tint = TRUE)
  cx <- c(X0 + 1.8, X0 + wz / 2 + 1.8); yy <- y3 - HEAD - 1.5
  txt("Count part (negative binomial, log link)", cx[1], yy, size = 6.6, face = "bold")
  txt("Zero-inflation part (logit)", cx[2], yy, size = 6.6, face = "bold")
  txt(paste("Maximum and minimum temperature", "Precipitation in the previous month", "Relative humidity",
            "Mesoregion × calendar month", "Year", "Offset: log(population)", sep = "\n"), cx[1], yy - LH(6.6) - .6, col = "#2b2b2b")
  txt(paste("Water supply coverage", "Sewage coverage", "Waste collection coverage", "Municipal sanitation plan",
            "Solid waste per 1,000 inhabitants", "log(population)", sep = "\n"), cx[2], yy - LH(6.6) - .6, col = "#2b2b2b")
  grid.segments(N(X0 + wz / 2), N(yy + .3), N(X0 + wz / 2), N(yy - 7 * LH(6.6) - .2), gp = gpar(col = S_HEAD[3], lwd = .8))
  txt("Random intercepts for municipality and observation (glmmTMB)", cx[1], y3 - h3 + 1.4 + LH(6.6), size = 6.6,
      face = "italic", col = INK2)
  xa <- x2[4] + w2[4] / 2
  arr(xa, y2 - h2 - E, xa, y3 + E)                                   # analytic sample -> model comparison
  arr(xm - E, y3 - h3 / 2, X0 + wz + E, y3 - h3 / 2)                 # comparison -> final model

  # ---- 4 diagnostics, robustness and regional analysis (the final model branches into three)
  y4 <- y3 - h3 - GV; h4 <- 29
  stage(y4, h4, 4, "Diagnostics\nand robustness")
  w4 <- (W - 2 * GH) / 3; x4 <- X0 + (0:2) * (w4 + GH)
  card(x4[1], y4, w4, h4, "Residual diagnostics",
       c("Simulated residuals (DHARMa):\noverdispersion, zero inflation", "Temporal autocorrelation\nwithin municipalities",
         "Moran's I (inverse distance and\n5 nearest neighbours)"), 4)
  card(x4[2], y4, w4, h4, "Sensitivity analyses",
       c("14 alternative specifications:\nseasonal, year and humidity terms,\ngridded climate, COVID-19 period,\nspatio-temporal term, subsets",
         "Climate lags of 0 to 3 months"), 4)
  card(x4[3], y4, w4, h4, "Regional heterogeneity",
       c("Mesoregion-specific slopes for\nTmax, humidity and precipitation\n(likelihood-ratio test)",
         "Maps of regional and municipal\nestimates and of P(structural zero)"), 4)
  yb <- y3 - h3 - GV / 2; xz <- X0 + wz / 2; xc4 <- x4 + w4 / 2
  seg(xz, y3 - h3, xz, yb)
  seg(min(xc4), yb, max(xc4), yb)
  for (xc in xc4) arr(xc, yb, xc, y4 + E)
  popViewport()
}
if (want("fig2")) save_fig(draw_workflow, "Fig2_workflow", h_mm = WF_H)

# ================= Fig. 3 Annual incidence maps (all 185 municipalities) ======================
inc_y <- raw %>% group_by(ibge7, yyyy) %>% summarise(inc = sum(dengue_cases) / mean(population) * 1e5, .groups = "drop")
st_y <- raw %>% group_by(yyyy, ibge7) %>% summarise(c = sum(dengue_cases), p = mean(population), .groups = "drop") %>%
  group_by(yyyy) %>% summarise(inc = sum(c) / sum(p) * 1e5)
if (want("fig3")) {
  brks <- c(-Inf, 0, 10, 50, 100, 250, 500, Inf)
  labs_cls <- c("0", ">0–10", "10–50", "50–100", "100–250", "250–500", "≥500")
  inc_y$cls <- cut(inc_y$inc, brks, labels = labs_cls, right = TRUE)
  cls_cols <- RAMP_INC; names(cls_cols) <- labs_cls
  n_mun <- n_distinct(raw$ibge7)
  maps <- lapply(2020:2023, function(y) {
    d <- pe_main %>% select(-any_of(c("inc", "cls"))) %>% left_join(inc_y %>% filter(yyyy == y), by = "ibge7")
    yl <- if (y == 2023) "2023 (January to June)" else as.character(y)
    sub <- sprintf("State incidence %.0f per 100,000; municipal median %.0f\nCases in %d of %d municipalities",
                   st_y$inc[st_y$yyyy == y], median(inc_y$inc[inc_y$yyyy == y]), sum(inc_y$inc[inc_y$yyyy == y] > 0), n_mun)
    p <- ggplot() + geom_sf(data = d, aes(fill = cls), colour = "white", linewidth = .08) + layer_bounds(.28) +
      scale_fill_manual(values = cls_cols, drop = FALSE, name = "Confirmed dengue cases per 100,000 inhabitants",
                        guide = guide_legend(nrow = 1, title.position = "top", label.position = "bottom",
                                             keywidth = unit(11, "mm"), keyheight = unit(2.8, "mm"))) +
      coord_pe + theme_map() + labs(title = bquote(bold(.(letters[y - 2019])) ~ ~ bold(.(yl))), subtitle = sub) +
      theme(plot.subtitle = element_text(size = 6.8, colour = INK2, lineheight = 1.1, margin = margin(b = 2)))
    if (y == 2020) p <- p + scale_bar(.5, loc = "br", px = 1, py = 1.2) + north(5.5, loc = "tl", px = 0, py = 0)
    p
  })
  fig3 <- wrap_plots(maps, ncol = 2) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.spacing.x = unit(0, "mm"), legend.title = element_text(hjust = .5))
  save_fig(fig3, "Fig3_incidence_maps", h_mm = 102)
}
write.csv(inc_y %>% group_by(yyyy) %>% summarise(municipalities_zero = sum(inc == 0), median_inc = median(inc), max_inc = max(inc)) %>%
            left_join(st_y %>% rename(state_inc = inc), by = "yyyy"), file.path(DIR_TAB, "Fig3_summary.csv"), row.names = FALSE)

# ================= Fig. 4 Monthly incidence by mesoregion (regional time series) ==============
if (want("fig4")) {
  STATE_LAB <- "Pernambuco (state)"
  ts <- bind_rows(
    raw %>% group_by(yyyymm) %>% summarise(inc = sum(dengue_cases) / sum(population) * 1e5) %>% mutate(meso = STATE_LAB),
    raw %>% mutate(meso = MESO[as.character(region)]) %>% group_by(meso, yyyymm) %>%
      summarise(inc = sum(dengue_cases) / sum(population) * 1e5, .groups = "drop")) %>%
    mutate(date = as.Date(paste0(yyyymm, "01"), "%Y%m%d"), meso = factor(meso, levels = c(STATE_LAB, MESO_ORDER)))
  # the state series repeated in every mesoregion panel as a reference
  ref <- ts %>% filter(meso == STATE_LAB) %>% select(date, inc) %>%
    tidyr::crossing(meso = factor(MESO_ORDER, levels = levels(ts$meso)))
  fill4 <- c("Pernambuco (state)" = "#cfc8be", MESO_FILL); line4 <- c("Pernambuco (state)" = "#4f4943", MESO_LINE)
  espin <- data.frame(xmin = as.Date("2020-03-01"), xmax = as.Date("2022-04-30"))
  lab4 <- data.frame(meso = factor(STATE_LAB, levels = levels(ts$meso)), x = as.Date("2021-03-31"))
  peak_sf <- ref %>% filter(meso == "São Francisco") %>% slice_max(inc, n = 1)
  fig4 <- ggplot(ts, aes(date, inc)) +
    geom_rect(data = espin, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "#f2efea") +
    geom_area(aes(fill = meso), alpha = .55) +
    geom_line(data = ref, colour = "#8d867d", linewidth = .4, linetype = "22") +
    geom_line(aes(colour = meso), linewidth = .6) +
    geom_text(data = lab4, aes(x = x, y = Inf, label = "COVID-19 public health emergency"), vjust = 1.7, family = FAM,
              size = 6.3 / .pt, colour = INK2, inherit.aes = FALSE) +
    geom_text(data = peak_sf, aes(x = date + 25, y = inc, label = "State"), hjust = 0, family = FAM, size = 6.3 / .pt,
              colour = "#7a736a", fontface = "italic") +
    facet_wrap(~ meso, ncol = 2, scales = "free_y") +
    scale_fill_manual(values = fill4, guide = "none") + scale_colour_manual(values = line4, guide = "none") +
    scale_x_date(date_breaks = "6 months", date_labels = "%b\n%Y", expand = expansion(c(.01, .03))) +
    scale_y_continuous(expand = expansion(c(0, .14)), breaks = pretty_breaks(3)) +
    labs(x = NULL, y = "Confirmed dengue cases per 100,000 inhabitants") + theme_ijbm(8) +
    theme(strip.text = element_text(face = "bold", size = 8, margin = margin(b = 2)), panel.spacing.y = unit(3.5, "mm"),
          panel.spacing.x = unit(6, "mm"), panel.grid.major.x = element_blank(),
          axis.line.x = element_line(colour = AXIS, linewidth = .3))
  save_fig(fig4, "Fig4_incidence_by_mesoregion", h_mm = 116)
}

# ================= Fig. 5 Seasonal cycle by mesoregion =======================================
if (want("fig5")) {
  mon <- raw %>% mutate(meso = MESO[as.character(region)]) %>%
    group_by(meso, yyyy, mm) %>% summarise(inc = sum(dengue_cases) / sum(population) * 1e5, rain = mean(precipitation),
                                            hum = mean(tc_humidity), tmax = mean(temp_max), .groups = "drop") %>%
    pivot_longer(c(inc, rain, hum, tmax), names_to = "var") %>%
    group_by(meso, mm, var) %>% summarise(mean = mean(value), lo = min(value), hi = max(value), .groups = "drop") %>%
    mutate(m = as.integer(mm), meso = factor(meso, levels = MESO_ORDER),
           var = factor(var, levels = c("inc", "rain", "hum", "tmax"),
                        labels = c("Dengue incidence\n(cases per 100,000)", "Precipitation\n(mm)", "Relative\nhumidity (%)",
                                   "Maximum\ntemperature (°C)")))
  vcol <- unname(VAR_LINE4); names(vcol) <- levels(mon$var)
  peaks <- mon %>% group_by(meso, var) %>% slice_max(mean, n = 1, with_ties = FALSE)
  fig5 <- ggplot(mon, aes(m, mean, colour = var, fill = var)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .2, colour = NA) +
    geom_line(linewidth = .65) + geom_point(size = .7) +
    geom_point(data = peaks, shape = 21, fill = "white", size = 1.7, stroke = .6) +
    facet_grid(var ~ meso, scales = "free_y", switch = "y") +
    scale_x_continuous(breaks = c(1, 4, 7, 10), labels = c("Jan", "Apr", "Jul", "Oct"), expand = expansion(.04)) +
    scale_y_continuous(breaks = pretty_breaks(3)) +
    scale_colour_manual(values = vcol, guide = "none") + scale_fill_manual(values = vcol, guide = "none") +
    labs(x = NULL, y = NULL) + theme_ijbm(8) +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = .5, colour = INK, size = 7.5),
          strip.text.x = element_text(face = "bold", size = 8), panel.spacing.x = unit(2.5, "mm"),
          panel.spacing.y = unit(3, "mm"), panel.grid.major.x = element_blank(),
          panel.background = element_rect(fill = "#fbfaf8", colour = NA))
  save_fig(fig5, "Fig5_seasonal_cycle", h_mm = 128)
}
