source("code/05_figures/plot-inputs.R")
suppressPackageStartupMessages(library(sf))
w <- st_as_sf(read.csv("data/figure-data/fig1/countries.csv"), wkt = "wkt", crs = 4326)
robin <- "+proj=robin"
wr <- st_transform(w, robin)
disp_lab <- label_number(scale_cut = cut_short_scale())
# (a) Rebuild the study grid and apply the published colour of each occupied cell.
grid <- st_make_grid(wr, cellsize = 250000, square = FALSE)
cells <- read_figure("fig1", "hexagons")
limits <- read_figure("fig1", "map-scale")
hex <- st_sf(geometry = grid[cells$id])
f1a_hex <- ggplot() + geom_sf(data = wr, fill = LAND, colour = "white", linewidth = 0.1) +
  geom_sf(data = hex, fill = cells$colour, colour = "white", linewidth = 0.05) +
  geom_blank(data = data.frame(disp = c(limits$minimum, limits$maximum)), aes(fill = disp), show.legend = TRUE) +
  scale_fill_gradient(low = "#c9dcf4", high = "#0b3d7a", trans = "log10", labels = disp_lab, name = "People displaced\nper 250 km cell") +
  coord_sf(crs = robin, expand = FALSE) + th_map + theme(legend.key.height = unit(6, "mm"))

# (b) donuts: hazard composition of events by region; % shown for slices >= 8%
ev_all <- read_figure("fig1", "composition")
dn <- ev_all[, .(region, hazard, N = events)][, share := N / sum(N), by = region]
tot <- ev_all[, .(n = sum(events), disp = sum(disp)), by = region][order(-n)]
dn[, `:=`(region = factor(region, levels = tot$region), hazard = factor(hazard, levels = names(HZ)))]
setorder(dn, region, hazard); dn[, ymax := cumsum(share), by = region][, `:=`(ymin = ymax - share, ymid = ymax - share / 2)]
tot[, lab := sprintf("%s\n%s disasters\n%s M displaced", sub("^(Middle East|Europe|East Asia) & ", "\\1 &\n", sub("^Sub-Saharan ", "Sub-Saharan\n", region)), format(n, big.mark = ","), formatC(disp / 1e6, format = "f", digits = 1))]
dn[, region := factor(tot$lab[match(region, tot$region)], levels = tot$lab)]
# In-panel labels at 6 pt. Each label is
# placed at the radius where its text box sits wholly inside its slice (0.25 mm clear of every edge), nearest
# the default radius 2.45; a slice too narrow to hold its label gets it just outside the ring, in dark text.
# Geometry is in mm at the 148 mm render: outer donut radius ~7.6 mm (x = 4); IBM Plex Sans digit 0.600 em,
# "%" 0.927 em, text height ~0.75 em.
LAB_PT <- 6; em_mm <- LAB_PT * 25.4 / 72
txt_w <- function(s) (nchar(gsub("%", "", s)) * 0.600 + 0.927 * grepl("%", s)) * em_mm
donut_r <- function(share, ymin, ymax, lab, R = 7.6, pad = 0.25) {
  w <- txt_w(lab) / 2; h <- 0.75 * em_mm / 2; rr <- c(2.45, rev(seq(1.5, 2.4, 0.05)), seq(2.5, 3.7, 0.05))
  if (share >= 0.3) return(2.45)
  for (r in rr[order(abs(rr - 2.45))]) {
    th <- 2 * pi * (ymin + ymax) / 2; cx <- r / 4 * R * sin(th); cy <- r / 4 * R * cos(th)
    px <- cx + c(-w, w, -w, w, 0, 0, -w, w); py <- cy + c(-h, -h, h, h, -h, h, 0, 0)   # corners and edge midpoints
    rho <- sqrt(px^2 + py^2); phi <- atan2(px, py) %% (2 * pi)
    a0 <- 2 * pi * ymin; a1 <- 2 * pi * ymax
    ok <- rho >= 0.9 / 4 * R + pad & rho <= R - pad & phi >= a0 & phi <= a1 &
          rho * sin(phi - a0) >= pad & rho * sin(a1 - phi) >= pad
    if (all(ok)) return(r)
  }
  th <- 2 * pi * (ymin + ymax) / 2   # does not fit: centre the box 0.3 mm outside the outer edge
  4 + (0.3 + w * abs(sin(th)) + h * abs(cos(th))) * 4 / R
}
dl <- dn[share >= 0.09][, lab := percent(share, accuracy = 1)][, xr := mapply(donut_r, share, ymin, ymax, lab)][, outside := xr > 4]
f1b <- ggplot(dn) + geom_rect(aes(xmin = 0.9, xmax = 4, ymin = ymin, ymax = ymax, fill = hazard), colour = "white", linewidth = 0.3) +
  geom_text(data = dl, aes(x = xr, y = ymid, label = lab, colour = hazard == "Landslide" | outside),
            size = LAB_PT / .pt, family = fam, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = INK, `FALSE` = "white"), guide = "none") +
  coord_polar(theta = "y", clip = "off") + scale_x_continuous(limits = c(0, 4), oob = oob_keep) + facet_wrap(~region, nrow = 1) +
  scale_fill_manual(values = HZ, name = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  th_map + theme(legend.position = "bottom", strip.text = element_text(size = 7, hjust = 0.5, face = "plain", lineheight = 0.95), strip.clip = "off",   # "Sub-Saharan Africa" was clipped by the strip box
                 panel.spacing.x = unit(4, "mm"), plot.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

# (c) Only the neighbour symbols are rasterised. Draw axes, shading, focal
# star, counts and the legend independently of the restricted observations.
symbols <- png::readPNG("data/figure-data/fig1/symbols.png", native = TRUE)
keys <- c("Same hazard type (flood)", "Different hazard type")
legend_keys <- data.frame(rel = factor(keys, levels = keys))
cnt <- read_figure("fig1", "window-counts")
f1c <- ggplot() +
  annotate("rect", xmin = -365, xmax = -31, ymin = 0, ymax = 100, fill = "#2a78d6", alpha = 0.08) +
  annotate("rect", xmin = -30, xmax = 30, ymin = 0, ymax = 100, fill = "#eb6834", alpha = 0.10) +
  geom_hline(yintercept = 100, linetype = "dashed", linewidth = 0.3, colour = INK2) +
  annotation_raster(symbols, -Inf, Inf, -Inf, Inf, interpolate = TRUE) +
  geom_point(data = legend_keys, aes(x = NA_real_, y = NA_real_, colour = rel, shape = rel),
             size = 1.6, na.rm = TRUE, show.legend = TRUE) +
  annotate("point", x = 0, y = 0, shape = 8, size = 2.6, colour = INK, stroke = 0.7) +
  annotate("text", x = 50, y = 8, label = "focal disaster", hjust = 0, size = LAB_PT / .pt, colour = INK, family = fam) +
  annotate("text", x = -198, y = 172, size = LAB_PT / .pt, colour = "#1d5aa6", family = fam, lineheight = 0.9,
           label = sprintf("Preceding disasters\n(31–365 days before)\n%d same, %d different", cnt$rec_same, cnt$rec_diff)) +
  annotate("text", x = 70, y = 50, hjust = 0, size = LAB_PT / .pt, colour = "#c4521f", family = fam, lineheight = 1.1,
           label = sprintf("Concurrent\n(±30 days)\n%d same,\n%d different", cnt$con_same, cnt$con_diff)) +
  annotate("text", x = -395, y = 96, label = "100 km\nbuffer", hjust = 0, vjust = 1, lineheight = 0.9, size = LAB_PT / .pt, colour = INK2, family = fam) +
  scale_colour_manual(values = c("#1d5aa6", "#eb6834"), name = "Other disasters") + scale_shape_manual(values = c(16, 17), name = "Other disasters") +
  scale_x_continuous(limits = c(-400, 270), breaks = c(-365, -180, -30, 30), labels = c("\u2212365", "\u2212180", "\u221230\u00a0\u00a0\u00a0", "\u00a0\u00a0\u00a030")) +   # 148 mm: non-breaking spaces push the \u221230 and 30 labels apart; 0 = star; ticks no longer collide; right limit leaves room for "focal disaster"
  scale_y_continuous(limits = c(0, 190), breaks = c(0, 50, 100, 150)) +
  labs(x = "Days relative to the focal disaster", y = "Distance from focal location (km)") +
  guides(colour = guide_legend(title.position = "top", nrow = 2), shape = guide_legend(title.position = "top", nrow = 2)) +   # 148 mm: legend stacked under panel c
  coord_cartesian(clip = "off") +
  th + theme(axis.title.y = element_text(margin = margin(l = 2, r = 1)),
             legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.justification = "left")

# (d) recurrence bands by hazard (event level)
BAND <- c("0" = "#dbe7f6", "1" = "#9fc0eb", "2–4" = "#4f8fdf", "5+" = "#1d5aa6")
hz <- read_figure("fig1", "bands")
hz[, `:=`(band = factor(band, levels = names(BAND)), hazard = factor(hazard, levels = rev(names(HZ))))]
f1d <- ggplot(hz, aes(share, hazard, fill = band)) + geom_col(width = 0.72, colour = "white", linewidth = 0.4) +
  # labels stacked on the full data (a subset restacks and misplaces them); a segment is labelled only if its
  # text plus 0.3 mm each side fits (bar length ~36 mm at the 148 mm render)
  geom_text(aes(label = fifelse(share * 36 >= txt_w(percent(share, accuracy = 1)) + 0.6, percent(share, accuracy = 1), ""), colour = band %in% c("2–4", "5+")),
            position = position_stack(vjust = 0.5), size = LAB_PT / .pt, family = fam, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK), guide = "none") +
  scale_fill_manual(values = BAND, name = "Preceding disasters of the same type\n(100 km, 31–365 days)") +
  guides(fill = guide_legend(title.position = "top", nrow = 1)) +   # 148 mm: title above the keys so it no longer runs into panel c's legend
  scale_x_continuous(labels = percent, expand = c(0, 0)) + labs(x = "Share of disasters", y = NULL) +
  th + theme(panel.grid.major.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom", legend.justification = "left")

# (e) share of events with a recent exposure history, 2013-2023 (2009-2012: 3-11 local events a year)
hist_y <- read_figure("fig1", "history")
hist_y[, type := factor(type, levels = c("same", "diff"), labels = c("Same hazard type", "Different hazard type"))]
f1e <- ggplot(hist_y, aes(Year, share, colour = type, linetype = type)) +
  geom_line(linewidth = 0.6) + geom_point(size = 0.9) +
  geom_text(data = data.table(Year = c(2013, 2016), share = c(0.68, 0.14), type = levels(hist_y$type)),   # 148 mm: left-aligned so the label is not cut at the axis
            aes(label = c("Same hazard type", "Different hazard type")), hjust = c(0, 0.5), size = LAB_PT / .pt, family = fam, lineheight = 0.85, show.legend = FALSE) +
  scale_colour_manual(values = c("#1d5aa6", "#eb6834"), guide = "none") + scale_linetype_manual(values = c("solid", "22"), guide = "none") +
  scale_x_continuous(breaks = seq(2013, 2023, 2), limits = c(2012.8, 2023.4)) +
  scale_y_continuous(labels = percent, limits = c(0, 0.8)) +
  labs(x = NULL, y = "Share with ≥1\npreceding disaster\n(100 km, 31–365 days)") + th

# (f) recorded displacement per year by hazard (all core records, local and national)
yr <- read_figure("fig1", "annual")[, hazard := factor(hazard, levels = rev(names(HZ)))]
f1f <- ggplot(yr, aes(Year, disp, fill = hazard)) + geom_col(width = 0.75, colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = HZ, breaks = names(HZ), name = NULL) + scale_y_continuous(expand = c(0, 0)) + scale_x_continuous(breaks = seq(2008, 2023, 3)) +
  labs(x = NULL, y = "People displaced\n(millions)") + th +
  theme(legend.position = "right", legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))

  fig1 <- f1a_hex / wrap_elements(full = f1b) / (f1c | f1d) / (f1e | f1f) + plot_layout(heights = c(1.0, 0.97, 0.95, 0.7)) + plot_annotation(tag_levels = "a") &
    theme(plot.margin = margin(1, 2, 1, 1), plot.tag = element_text(face = "bold", size = 8, family = fam))   # tag style also for the wrapped panel b
  save_fig(fig1, "fig1", 180, 212)
