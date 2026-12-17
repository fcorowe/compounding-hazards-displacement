# Convert the restricted Figure 1 inputs to display geometry and summaries.
# The scale endpoints describe the full map. Individual cells carry only colour.
write_map <- function(pts, world) {
  robin <- "+proj=robin"
  projected <- st_transform(st_as_sf(pts, coords = c("lon", "lat"), crs = 4326), robin)
  grid <- st_make_grid(st_transform(world, robin), cellsize = 250000, square = FALSE)
  cells <- st_sf(id = seq_along(grid), geometry = grid)
  joined <- as.data.table(st_drop_geometry(st_join(projected, cells, join = st_within)))
  totals <- joined[, .(disp = sum(disp)), by = id][order(id)]
  stopifnot(!anyNA(totals), all(totals$disp > 0))
  palette <- scale_fill_gradient(low = "#c9dcf4", high = "#0b3d7a", trans = "log10")
  values <- palette$transform(totals$disp)
  palette$train(values)
  put("fig1", "hexagons", data.table(id = totals$id, colour = palette$map(values)))
  put("fig1", "map-scale", data.table(minimum = min(totals$disp), maximum = max(totals$disp)))
}

# Render the neighbour symbols once from the restricted sample. The public
# figure reads only a transparent bitmap and the four aggregate counts.
write_schematic <- function(nb) {
  markers <- nb[, .(same = hazard == "Flood", dt, km)]
  put("fig1", "window-counts", markers[km <= 100, .(
    rec_same = sum(dt >= -365 & dt <= -31 & same),
    rec_diff = sum(dt >= -365 & dt <= -31 & !same),
    con_same = sum(abs(dt) <= 30 & same),
    con_diff = sum(abs(dt) <= 30 & !same))])
  # At the study width the plotting panel measures 35.6 by 35.4 mm.
  # Match the 5% expansion of each axis and snap centres to the 600 dpi grid.
  width <- 841L
  height <- 837L
  x <- round(width * ((markers$dt + 400) / 670 + 0.05) / 1.1)
  y <- round(height * (markers$km / 190 + 0.05) / 1.1)
  stopifnot(all(x > 0 & x < width), all(y > 0 & y < height))
  target <- file.path("data", "figure-data", "fig1", "symbols.png")
  ragg::agg_png(target, width, height, units = "px", res = 600, background = "transparent")
  on.exit(grDevices::dev.off())
  grid::grid.newpage()
  grid::grid.points(x / width, y / height, default.units = "npc",
                    pch = ifelse(markers$same, 16L, 17L),
                    gp = grid::gpar(col = ifelse(markers$same, "#1d5aa6", "#eb6834"),
                                    fontsize = 1.6 * ggplot2::.pt + 0.5 * ggplot2::.stroke / 2,
                                    lwd = 0.5 * ggplot2::.stroke / 2))
}

write_annual <- function(annual, sizes) {
  totals <- copy(annual)
  totals[sizes[N == 1], on = .(Year, hazard), disp := round(disp, 3)]
  put("fig1", "annual", totals)
}
