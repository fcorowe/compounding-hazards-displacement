# fig1

Prepared by `code/04_analyses/01_descriptive-figures.R` and read by `code/05_figures/01_global-patterns.R`.

The [display input functions](../../../code/04_analyses/figure-one-inputs.R) prepare the map, schematic and annual series. Composition and annual sums count each disaster once.

### annual.csv

`Year` reporting year · `hazard` hazard family · `disp` millions of displacements. Where only one disaster contributes to a year and hazard, the plotted total is rounded to the nearest thousand. A displayed zero can therefore represent fewer than 500 displacements. Use the published descriptive statistics for overall totals.

### bands.csv

`hazard` hazard family · `band` prior same-type count category · `N` record count · `share` fraction (0–1).

### composition.csv

`region` world region · `hazard` hazard family · `events` disasters · `disp` displacements.

### countries.csv

`wkt` Natural Earth 1:110m polygons in WKT, EPSG:4326, excluding Antarctica.

### history.csv

`Year` reporting year · `n` observations · `type` same or different hazard · `share` fraction (0–1).

### hexagons.csv

`id` grid cell number · `colour` hex colour on the logarithmic displacement scale. The grid uses 250 km hexagons in the Robinson projection. Within each cell, the map sums allocations after imposing a minimum of one per location. Only the colour of each occupied cell is retained.

### map-scale.csv

`minimum` and `maximum` give the endpoints for the map legend.

### symbols.png

Transparent 600 dpi layer containing the neighbouring disaster symbols for panel c. The restricted preparation script draws them on an 841 × 837 pixel grid. The plotting script places the layer over the shaded time windows and draws the axes, focal star, labels and legend. The colours and shapes distinguish floods from other hazards.

### window-counts.csv

`rec_same` and `rec_diff` count preceding disasters of the same and different types within 100 km and 31–365 days. `con_same` and `con_diff` count concurrent disasters within 100 km and 30 days either side of the focal date.
