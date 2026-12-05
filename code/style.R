# Figure style shared by 11_figures_descriptive.R and 12_figures_model.R.
#   Pastel palette; mesoregion and line colours checked for colour-vision deficiency; sequential
#   ramps with monotonic lightness; diverging ramp with a neutral midpoint.
#   Figures: 174 mm wide, Arial, saved as SVG, PNG (300 dpi) and TIFF (600 dpi, LZW).
FAM  <- "Arial"; INK <- "#1f1f1f"; INK2 <- "#5f5f5f"; GRID <- "#ebe8e3"; AXIS <- "#c9c4bc"

MESO_ORDER <- c("São Francisco", "Sertão", "Agreste", "Zona da Mata", "Metropolitan Recife")   # west -> east
MESO_FILL  <- setNames(c("#5fb7e5", "#ffb86b", "#f27a9b", "#8fd16a", "#9d8df1"), MESO_ORDER)  # sky, apricot, rose, leaf, lavender
MESO_LINE  <- setNames(c("#2b86bf", "#d9822a", "#c94f73", "#4f9a2e", "#6a59c9"), MESO_ORDER)  # deeper tones for lines/points
EXCL   <- "#d9d5ce"                                   # excluded municipalities (warm light grey)
ACCENT <- "#f27a9b"

VAR_LINE  <- c(incidence = "#e2558e", precipitation = "#2b9fd9", temperature = "#f59e2b")      # raspberry, azure, amber
RAMP_INC  <- c("#f4f1ec", "#fde7a7", "#fbc683", "#f7a082", "#ea7b93", "#c75ea6", "#8a4fa8")   # 0 class + pastel sunset
RAMP_RAIN <- c("#e9f8ec", "#bfeccd", "#8fdcc0", "#5fc6b8", "#3aa9b0", "#2b88a6", "#2a6593")   # mint -> teal
RAMP_TEMP <- c("#fff1c9", "#fdd99b", "#fbbd7c", "#f79c6b", "#ef7b64", "#de5c67", "#bf4570")   # butter -> coral
RAMP_PZ   <- c("#f4eefb", "#e1d3f5", "#cbb6ee", "#b39ae3", "#9a80d6", "#8068c4", "#6553ad")   # lilac
DIV       <- c("#1f9e9a", "#62bdb7", "#aad9d3", "#f2efe9", "#f4bfd0", "#e889ad", "#cf5a8c")   # teal <- neutral -> rose

# workflow stages (pastel fill, deep accent, lighter fill)
S_FILL  <- c("#bfe1f5", "#ffd9ae", "#f9c6d5", "#d9d1fa")
S_DEEP  <- c("#2b86bf", "#d9822a", "#c94f73", "#6a59c9")
S_FILL2 <- c("#e4f2fb", "#ffeedb", "#fde5ec", "#eeeafd")
S_HEAD  <- c("#a6d5f1", "#ffc98f", "#f7adc2", "#c6bcf7")     # card headers (mid tone, dark text)

# map context (neighbouring states, sea)
LAND <- "#f5f2ed"; LAND_LINE <- "#ffffff"; OCEAN <- "#e3eef6"; OCEAN_TXT <- "#5b8fb6"; STATE_TXT <- "#9a9389"
VAR_LINE4 <- c(incidence = "#e2558e", precipitation = "#2b9fd9", humidity = "#7a62d6", temperature = "#f08a1c")

# panel title: bold lowercase letter + plain description
ttl <- function(letter, text = NULL) if (is.null(text)) bquote(bold(.(letter))) else bquote(bold(.(letter)) ~ ~ .(text))

theme_ijbm <- function(base = 8) theme_minimal(base_size = base, base_family = FAM) +
  theme(text = element_text(colour = INK), axis.text = element_text(colour = INK2, size = base - 1),
        axis.title = element_text(colour = INK2, size = base), panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = .3), strip.text = element_text(colour = INK, size = base, hjust = 0),
        plot.title = element_text(size = base + 1, face = "plain", hjust = 0, margin = margin(b = 3)),
        plot.title.position = "plot",
        legend.text = element_text(colour = INK2, size = base - 1), legend.title = element_text(colour = INK2, size = base),
        plot.margin = margin(3, 4, 3, 3))
theme_map <- function(base = 8) theme_void(base_size = base, base_family = FAM) +
  theme(text = element_text(colour = INK), plot.title = element_text(size = base + 1, face = "plain", hjust = 0, margin = margin(b = 3)),
        legend.text = element_text(colour = INK2, size = base - 1), legend.title = element_text(colour = INK2, size = base),
        plot.margin = margin(3, 4, 3, 3))

# text with a white halo, kept at the given position (ggrepel used only for the halo)
halo_text <- function(data, mapping, size = 7, face = "plain", colour = INK, r = .14, ...)
  ggrepel::geom_text_repel(data = data, mapping = mapping, family = FAM, size = size / .pt, fontface = face, colour = colour,
                           bg.colour = "white", bg.r = r, force = 0, force_pull = 0, max.iter = 0, max.time = 0,
                           min.segment.length = Inf, box.padding = 0, point.padding = 0, seed = 1, inherit.aes = FALSE, ...)

# p: a ggplot/patchwork object, or a function that draws with grid
save_fig <- function(p, name, w_mm = 174, h_mm, dir = DIR_FIG) {
  draw <- function() if (is.function(p)) p() else print(p)
  svglite::svglite(file.path(dir, paste0(name, ".svg")), width = w_mm / 25.4, height = h_mm / 25.4, bg = "white")
  draw(); invisible(dev.off())
  ragg::agg_png(file.path(dir, paste0(name, ".png")), width = w_mm, height = h_mm, units = "mm", res = 300, background = "white")
  draw(); invisible(dev.off())
  ragg::agg_tiff(file.path(dir, paste0(name, ".tiff")), width = w_mm, height = h_mm, units = "mm", res = 600,
                 background = "white", compression = "lzw")
  draw(); invisible(dev.off())
  cat("saved", name, "(svg, png, tiff)\n")
}
