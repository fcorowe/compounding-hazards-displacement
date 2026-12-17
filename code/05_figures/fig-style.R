# Shared styling for all figures.
# Requires ggplot2 and fig_dir to be defined by the caller.
# GDSL typeface at Nature sizes: 7 pt text, 8 pt bold tags and 6 pt labels in Figure 1.
fonts_available <- function() tryCatch(unique(trimws(unlist(strsplit(system("fc-list : family", intern = TRUE), ",")))),
                                       error = function(e) character())
fam <- local({ f <- c("IBM Plex Sans", "Helvetica", "Helvetica Neue", "TeX Gyre Heros", "Arial", "Liberation Sans"); h <- f[f %in% fonts_available()]
               if (length(h)) h[1] else "sans" })
# On macOS, fontconfig can see user fonts before Core Text does. Give ragg
# the same faces as Cairo for this R session if its normal lookup misses Plex.
if (fam == "IBM Plex Sans" && requireNamespace("ragg", quietly = TRUE) &&
    !fam %in% systemfonts::system_fonts()$family) {
  faces <- vapply(c("Regular", "Bold"), function(style) {
    system2("fc-match", c("-f", "%{file}", shQuote(paste0(fam, ":style=", style))), stdout = TRUE)
  }, character(1))
  systemfonts::register_font(fam, plain = faces[1], bold = faces[2])
}
HZ  <- c(Flood = "#2a78d6", Storm = "#1baf7a", Landslide = "#eda100", Wildfire = "#e34948", "Extreme temperature" = "#9b2f6e")   # plum added 29 Oct; worst CVD dE vs other hazards 20.7
SHP <- c(Flood = 16, Storm = 17, Landslide = 15, Wildfire = 18, "Extreme temperature" = 25)
EST <- c("Total displacement (PPML)" = "#2a78d6", "Typical displacement (OLS)" = "#eb6834")   # outcome-first labels in every figure
PRE <- "#2a78d6"; LATER <- "#9aa0a6"   # one blue for "preceding" across figures (= PPML blue); grey for later/unadjusted series
# Axis numbers without trailing zeros (0.5, 1, 10 rather than 0.5, 1.0, 10.0)
lab_num <- function(x) {
  labels <- vapply(x, function(v) if (is.na(v)) NA_character_ else
    format(v, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "")
  sub("^-", "\u2212", labels)
}
# Log-ratio breaks that adapt to the panel range, so narrow panels still get more than one tick
ratio_breaks <- function(lim) { cand <- c(0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 10, 30, 100)
  if (lim[2] / lim[1] < 2.2) cand <- c(0.75, 1, 1.5, 2)
  if (lim[2] / lim[1] > 5) cand <- c(0.1, 0.5, 1, 2, 4, 8)
  if (lim[2] / lim[1] > 50) cand <- c(0.1, 0.3, 1, 3, 10, 30, 100)
  if (lim[2] / lim[1] > 500) cand <- c(0.01, 0.1, 1, 10, 100, 1000)
  cand[cand >= lim[1] & cand <= lim[2]] }
dash <- function(x) gsub("(\\d)-(\\d)", "\\1\u2013\\2", x)   # en dash in numeric ranges ("2-4" -> "2–4")
INK <- "#222222"; INK2 <- "#555555"; GRID <- "grey85"; LAND <- "#eeede9"
# Tufte-aligned theme (theme_fr_tufte pattern): sparse non-data ink, pale y grid only, thin axis lines,
# no in-figure titles (titles live in captions).
th <- theme_minimal(base_family = fam, base_size = 7) +
  theme(text = element_text(colour = INK), panel.grid = element_blank(),
        panel.grid.major.y = element_line(colour = GRID, linewidth = 0.25),
        axis.line = element_line(colour = "grey35", linewidth = 0.25), axis.ticks = element_line(colour = "grey35", linewidth = 0.25),
        axis.ticks.length = unit(1, "mm"), axis.text = element_text(colour = INK2, size = 7), axis.title = element_text(colour = INK, size = 7),
        plot.title = element_blank(), plot.tag = element_text(face = "bold", size = 8, family = fam),
        legend.text = element_text(colour = INK2, size = 7), legend.title = element_text(colour = INK, size = 7),
        legend.key.size = unit(3, "mm"), strip.text = element_text(colour = INK, face = "bold", size = 7, hjust = 0))
th_map <- th + theme(axis.text = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
                     panel.grid = element_blank(), panel.grid.major.y = element_blank())
# Cairo where it loads (Linux/cloud, macOS with XQuartz); otherwise macOS Quartz devices, which also embed the fonts
# and give exact point sizes.
has_cairo <- isTRUE(tryCatch({ f <- tempfile(fileext = ".pdf"); suppressWarnings(cairo_pdf(f)); dev.off(); file.exists(f) && file.size(f) > 0 },
                             error = function(e) FALSE))
save_fig <- function(p, name, w, h) {
  # Optional rescale to the manuscript text width: FIG_WIDTH_MM=148 draws full-width
  # figures at 148 mm so 7 pt text prints at 7 pt in the Word manuscript and arXiv PDF. Unset = original sizes.
  fw <- suppressWarnings(as.numeric(Sys.getenv("FIG_WIDTH_MM", "")))
  if (!is.na(fw) && w >= 170) { h <- h * fw / w; w <- fw }
  pdf_device <- if (has_cairo) cairo_pdf else function(filename, width, height, ...) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, bg = "transparent")
  }
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = pdf_device)
  # ggplot2 3.5 uses ragg::agg_png for "png" when available.
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, units = "mm",
         dpi = 300, bg = "white", device = "png")
}
