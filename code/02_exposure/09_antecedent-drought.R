# 09_antecedent-drought.R
# Drought is measured as a condition preceding each sudden-onset event.
#
# Source: SPEIbase v2.10 (Begueria et al. 2024, DIGITAL.CSIC, doi:10.20350/digitalCSIC/16497; ODbL 1.0),
#         monthly SPEI at 3-, 6- and 12-month timescales, 0.5 degree, 1901-2023.
# Timing: SPEI of the calendar month BEFORE the event's start month, so the index summarises the
#         water balance over the k months preceding the hazard and excludes the event itself.
# Space : cell-area-weighted (cos latitude) mean over 0.5-degree cells whose centres lie within r km
#         (great-circle) of the location (Local records), of any location of the event (event level,
#         union of buffers), or inside the national territory (national model; Natural Earth 1:50m).
#         If no cell centre falls within r, the nearest valid cell is used.
# Drought: SPEI <= -1 (moderate or worse) as a binary indicator; continuous SPEI retained.
# Output : $OUT_DIR/antecedent-drought-records.rds, -events.rds, -national.rds
# Run    : DATA_DIR=... SPEI_DIR=... OUT_DIR=... Rscript code/02_exposure/09_antecedent-drought.R

suppressPackageStartupMessages({ library(terra); library(data.table); library(sf); library(rnaturalearth); library(countrycode) })
popmove  <- Sys.getenv("DATA_DIR", "restricted")
spei_dir <- Sys.getenv("SPEI_DIR", file.path(popmove, "inputs/slow-onsets/droughts/speibase-v2.10"))
out_dir  <- Sys.getenv("OUT_DIR", "build")
d <- readRDS(Sys.getenv("SAMPLE", file.path(out_dir, "analysis-sample.rds")))

RADII <- c(50, 100, 200); SCALES <- c("03", "06", "12"); THRESH <- -1; EARTH_KM <- 6371.0088

# ---- load SPEI for 2007-01..2023-12 into memory (cells x months) ---------------------------
load_spei <- function(k) {
  r  <- rast(file.path(spei_dir, sprintf("spei%s.nc", k)))
  tt <- time(r); keep <- which(tt >= as.Date("2007-01-01"))
  m  <- values(r[[keep]], mat = TRUE)                     # ncell x months, cell order = terra
  list(m = m, ym = format(tt[keep], "%Y-%m"))
}
S <- setNames(lapply(SCALES, load_spei), SCALES)
tmpl <- rast(file.path(spei_dir, "spei06.nc"))[[1]]
xy   <- xyFromCell(tmpl, 1:ncell(tmpl)); cell_lon <- xy[, 1]; cell_lat <- xy[, 2]
valid <- !is.na(S[["06"]]$m[, 1])

month_before <- function(date) format(seq(as.Date(format(date, "%Y-%m-01")), by = "-1 month", length.out = 2)[2], "%Y-%m")

hav <- function(lat1, lon1, lat2, lon2) {
  h <- sin((lat2 - lat1) * pi / 360)^2 + cos(lat1 * pi / 180) * cos(lat2 * pi / 180) * sin((lon2 - lon1) * pi / 360)^2
  2 * EARTH_KM * asin(sqrt(pmin(1, h)))
}
# cells (valid) within r km of any of the points; returns list by radius of cell indices
cells_near <- function(lats, lons) {
  box <- which(valid & abs(cell_lat - mean(lats)) <= diff(range(lats)) / 2 + 3.2)
  dmin <- rep(Inf, length(box))
  for (p in seq_along(lats)) dmin <- pmin(dmin, hav(lats[p], lons[p], cell_lat[box], cell_lon[box]))
  lapply(RADII, function(r) { s <- box[dmin <= r]; if (!length(s) && length(box)) s <- box[which.min(dmin)]; s })
}
summarise_cells <- function(cl, ym) {
  out <- list()
  for (k in SCALES) {
    j <- match(ym, S[[k]]$ym)
    for (q in seq_along(RADII)) {
      s <- cl[[q]]; v <- if (is.na(j) || !length(s)) NA_real_ else
        weighted.mean(S[[k]]$m[s, j], cos(cell_lat[s] * pi / 180), na.rm = TRUE)
      out[[sprintf("spei%s_%d", k, RADII[q])]] <- v
    }
  }
  as.data.table(out)
}

# ---- record level: every Local in-scope record --------------------------------------------
rec <- d[(in_core | in_sens) & precision == "Local" & !bad_coordinate, .(row_id, event_ID, lat, lon, date)]
rec[, ym := vapply(date, month_before, "")]
R <- rbindlist(lapply(seq_len(nrow(rec)), function(i) summarise_cells(cells_near(rec$lat[i], rec$lon[i]), rec$ym[i])))
R <- cbind(rec[, .(row_id, event_ID, ym_before = ym)], R)

# ---- event level: union of an event's Local locations --------------------------------------
ev <- rec[, .(lats = list(lat), lons = list(lon), ym = ym[1]), by = event_ID]
E <- rbindlist(lapply(seq_len(nrow(ev)), function(i) summarise_cells(cells_near(ev$lats[[i]], ev$lons[[i]]), ev$ym[i])))
E <- cbind(ev[, .(event_ID, ym_before = ym)], E)

# ---- national: national Countrywide records --------------------------------------------------
w <- ne_countries(scale = 50, returnclass = "sf")[, c("iso_a3_eh", "name")]
names(w)[1] <- "iso3"
w <- w[w$iso3 != "-99", ]
cid <- terra::rasterize(vect(w), tmpl, field = "iso3")
cell_iso <- as.character(values(cid)[, 1]); lv <- levels(cid)[[1]]
if (!is.null(lv) && is.data.frame(lv)) cell_iso <- lv[[2]][match(values(cid)[, 1], lv[[1]])]
nat <- d[in_core == TRUE & national_record == TRUE, .(Country = Country[1], date = date[1], lat = lat[1], lon = lon[1]), by = event_ID]
nat[, iso3 := countrycode(Country, "country.name", "iso3c", warn = FALSE,
                          custom_match = c("Kosovo" = "XKX", "Abyei Area" = "SDN", "Abyei" = "SDN"))]
nat[, ym := vapply(date, month_before, "")]
N <- rbindlist(lapply(seq_len(nrow(nat)), function(i) {
  s <- which(valid & cell_iso %in% nat$iso3[i])
  if (!length(s)) { dd <- hav(nat$lat[i], nat$lon[i], cell_lat[valid], cell_lon[valid]); s <- which(valid)[which.min(dd)] }
  o <- list(n_cells = length(s))
  for (k in SCALES) { j <- match(nat$ym[i], S[[k]]$ym)
    o[[sprintf("spei%s_nat", k)]] <- if (is.na(j)) NA_real_ else weighted.mean(S[[k]]$m[s, j], cos(cell_lat[s] * pi / 180), na.rm = TRUE)
    o[[sprintf("spei%s_nat_share_drought", k)]] <- if (is.na(j)) NA_real_ else   # share of national area in drought
      sum(cos(cell_lat[s] * pi / 180) * (S[[k]]$m[s, j] <= THRESH), na.rm = TRUE) / sum(cos(cell_lat[s] * pi / 180)) }
  as.data.table(o)
}))
N <- cbind(nat[, .(event_ID, Country, iso3, ym_before = ym)], N)

for (X in list(R, E)) for (v in grep("^spei", names(X), value = TRUE)) set(X, j = paste0(v, "_drought"), value = as.integer(X[[v]] <= THRESH))
saveRDS(R, file.path(out_dir, "antecedent-drought-records.rds"))
saveRDS(E, file.path(out_dir, "antecedent-drought-events.rds"))
saveRDS(N, file.path(out_dir, "antecedent-drought-national.rds"))
cat("records", nrow(R), "events", nrow(E), "national", nrow(N), " unmatched iso3:", sum(is.na(N$iso3)), "\n")
print(R[, lapply(.SD, function(x) round(mean(x, na.rm = TRUE), 3)), .SDcols = patterns("_100_drought$")])
print(N[, .(spei06_nat_drought_share_mean = round(mean(spei06_nat <= THRESH, na.rm = TRUE), 3))])
