# 15_analysis-sample.R
# Stage 1 analysis sample and exposure histories.
# Defines the hazard scope, location precision, exposure histories
# and the geodesic distance convention. Covariates are joined later from
# outputs/events-buffers-geodesic/ (script 13).
#
# Inputs  : $DATA_DIR/outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg
# Outputs : $OUT_DIR/analysis-sample.rds   one row per event-location record, with flags and exposure counts
#           $OUT_DIR/local-events.rds      one row per Local event (event level): reported total, union histories
#           $OUT_DIR/national-sample.rds   one row per national (Countrywide) event, full displacement
#           $OUT_DIR/filter-summary.csv    events, rows and displacement retained at each step
#           $OUT_DIR/exposure-prevalence.csv share of Local records with >=1 prior/concurrent record

suppressPackageStartupMessages({ library(sf); library(data.table) })

popmove <- Sys.getenv("DATA_DIR", "restricted")
out_dir <- Sys.getenv("OUT_DIR", "build")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

RADII      <- c(50, 100, 150, 200, 250, 300)  # km, paired with population buffers
CONC_DAYS  <- 30                               # concurrent band: |dt| <= 30 days, symmetric
REC_WIN    <- c(90, 365, 730)                  # recurrence: 31..W days before; 365 primary
EARTH_KM   <- 6371.0088

# ---- read event-location records ---------------------------------------------------------
g  <- st_read(file.path(popmove, "outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg"),
              quiet = TRUE)
xy <- st_coordinates(g)
d  <- as.data.table(st_drop_geometry(g))
d[, `:=`(row_id = .I, fid = .I, lon = xy[, 1], lat = xy[, 2], date = as.IDate(Event.Date..Start.))]
d[World.Region == "Sub Saharan Africa", World.Region := "Sub-Saharan Africa"]   # 8 events spelt inconsistently in the master

# ---- apply final geocoding decisions (05_final-locations.R) -----------------------
# corrected coordinates and countries; foreign, non-geographic and unresolved locations dropped;
# river names replaced by riparian provinces; records left without a Local location become national.
fl_file <- file.path(out_dir, "final-locations.csv")
if (!file.exists(fl_file)) stop("run 12e/12f first")
fl <- fread(fl_file, encoding = "UTF-8"); fr <- fread(file.path(out_dir, "final-records.csv"), encoding = "UTF-8")
orig <- copy(d)
d <- d[fid %in% fl[gstatus %in% c("original", "corrected"), fid]]
cor <- fl[gstatus == "corrected", .(fid, lat_c = lat, lon_c = lon, country_c = Country)]
d[cor, on = "fid", `:=`(lat = i.lat_c, lon = i.lon_c, Country = i.country_c)]
riv <- fl[gstatus == "river", .(fid_new = fid, src = (fid - 100000L) %/% 10L, Location_new = Location, lat_r = lat, lon_r = lon)]
rv_rows <- orig[riv, on = c(fid = "src")][, `:=`(fid = fid_new, Location = Location_new, lat = lat_r, lon = lon_r)][, names(orig), with = FALSE]
d <- rbind(d, rv_rows)
# national reclassification: one national row per record that lost all Local locations
nat_ids <- fr[national_reclass == TRUE, event_ID]
nr <- orig[event_ID %in% nat_ids][, .SD[1], by = event_ID][, `:=`(Location = Country, Geolocation.Type = "Countrywide", lat = NA_real_, lon = NA_real_)]
d <- rbind(d[!(event_ID %in% nat_ids)], nr[, names(orig), with = FALSE])
d[, gstatus := fifelse(fid %in% cor$fid, "corrected", fifelse(fid >= 100000L, "river",
                fifelse(event_ID %in% nat_ids, "national_reclass", "original")))]
# geocode-third-pass-approved.csv (code/01_sample/14_third-pass-approved.R): final coordinate, and label where renamed,
# for each master fid changed or explicitly held by the approved audit reviews. The alternative geocoding scope skips this layer.
tp_file <- file.path(out_dir, "geocode-third-pass-approved.csv")
if (Sys.getenv("SCOPE_GEO", "main") != "before_third_pass" && file.exists(tp_file)) {
  tp <- fread(tp_file, encoding = "UTF-8")
  d[tp, on = "fid", `:=`(lat = i.lat, lon = i.lon)]
  lab <- tp[!is.na(location_label) & location_label != ""]
  if (nrow(lab)) d[lab, on = "fid", Location := i.location_label]
  d[fid %in% tp$fid, gstatus := "corrected3"]
  cat("third-pass approved corrections applied:", sum(d$fid %in% tp$fid), "location rows\n")
}
d[, row_id := .I]

# ---- hazard scope -------------------------------------------------------------------
d[, hazard := fcase(
  Hazard.Type == "Flood", "Flood",
  Hazard.Type == "Storm", "Storm",
  Hazard.Type == "Wildfire", "Wildfire",
  Hazard.Type == "Mass Movement" & Hazard.Sub.Type == "Landslide/Wet Mass Movement", "Landslide",
  Hazard.Type == "Extreme Temperature" & Hazard.Sub.Type %chin% c("Cold Wave", "Heat Wave"), "Extreme temperature",
  Hazard.Type == "Wave Action", "Wave action",
  default = NA_character_)]
# The alternative hazard scope includes extreme temperature only in the supplementary sensitivity analysis.
scope <- Sys.getenv("SCOPE", "main")
CORE <- c("Flood", "Storm", "Wildfire", "Landslide", if (scope != "without_temperature") "Extreme temperature")
d[, in_core := hazard %chin% CORE]
d[, in_sens := hazard %chin% setdiff(c("Extreme temperature", "Wave action"), CORE)]

# ---- location precision -------------------------------------------------------------
d[, precision := fcase(Geolocation.Type == "Local", "Local",
                       Geolocation.Type == "Regional", "Regional",
                       Geolocation.Type == "Countrywide", "Countrywide",
                       default = "Mixed")]
d[, location_is_country := tolower(trimws(Location)) == tolower(trimws(Country))]
d[, n_rows_event := .N, by = event_ID]
d[, incomplete_geocode := location_count > n_rows_event]            # the 362 events
d[, national_record := precision == "Countrywide" & location_is_country]
d[, foreign_name := precision == "Countrywide" & !location_is_country]  # multi-country storms, to fix
d[, dup_key := duplicated(d, by = c("event_ID", "Location")) |
               duplicated(d, by = c("event_ID", "Location"), fromLast = TRUE)]
d[, single_location := n_rows_event == 1 & location_count == 1]
d[, bad_coordinate := precision != "Countrywide" & (!is.finite(lon) | abs(lon) > 180 | abs(lat) > 90)]
d[, outside_country := FALSE]                 # resolved upstream (12b-12f)
d[, geocode_error := bad_coordinate]

# Population epoch matched to event year: nearest available WorldPop/GHSL epoch
d[, epoch := fifelse(Year <= 2012L, 2010L, fifelse(Year <= 2017L, 2015L, 2020L))]

# ---- exposure histories (Local records, great-circle distance) ----------------------
# Neighbour set: Local, in-scope records of OTHER events. Each record remains an observation.
hav <- function(lat1, lon1, lat2, lon2) {
  p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  h <- sin((p2 - p1) / 2)^2 + cos(p1) * cos(p2) * sin((lon2 - lon1) * pi / 360)^2
  2 * EARTH_KM * asin(sqrt(pmin(1, h)))
}
nb <- d[in_core == TRUE & precision == "Local" & !geocode_error][order(date)]
foc <- d[(in_core | in_sens) & precision == "Local" & !geocode_error, which = TRUE]
tN <- as.integer(nb$date)

cols <- c(outer(paste0(c("conc_same_", "conc_diff_"), CONC_DAYS), paste0("_", RADII), paste0))
for (w in REC_WIN) cols <- c(cols, c(outer(paste0(c("rec_same_", "rec_diff_"), w), paste0("_", RADII), paste0)))
M <- matrix(0L, nrow = length(foc), ncol = length(cols), dimnames = list(NULL, cols))

lo_idx <- findInterval(as.integer(d$date[foc]) - max(REC_WIN) - 1, tN) + 1
hi_idx <- findInterval(as.integer(d$date[foc]) + CONC_DAYS, tN)
for (q in seq_along(foc)) {
  i <- foc[q]
  if (hi_idx[q] < lo_idx[q]) next
  j <- lo_idx[q]:hi_idx[q]
  j <- j[nb$event_ID[j] != d$event_ID[i]]
  if (!length(j)) next
  dist <- hav(d$lat[i], d$lon[i], nb$lat[j], nb$lon[j])
  dt   <- as.integer(d$date[i]) - tN[j]          # > 0: neighbour occurred before
  same <- nb$hazard[j] == d$hazard[i]
  ej   <- nb$event_ID[j]
  # counts are of distinct IDMC records (event_IDs), not of their location rows
  for (r in RADII) {
    inr <- dist <= r
    cc <- inr & abs(dt) <= CONC_DAYS
    M[q, paste0("conc_same_", CONC_DAYS, "_", r)] <- uniqueN(ej[cc & same])
    M[q, paste0("conc_diff_", CONC_DAYS, "_", r)] <- uniqueN(ej[cc & !same])
    for (w in REC_WIN) {
      rc <- inr & dt > CONC_DAYS & dt <= w
      M[q, paste0("rec_same_", w, "_", r)] <- uniqueN(ej[rc & same])
      M[q, paste0("rec_diff_", w, "_", r)] <- uniqueN(ej[rc & !same])
    }
  }
}

# ---- Event-level exposure histories: distinct records within ANY of the event's buffers --
foc_ev <- d[foc, .(lat = list(lat), lon = list(lon), date = date[1], hazard = hazard[1]), by = event_ID]
ME <- matrix(0L, nrow = nrow(foc_ev), ncol = length(cols), dimnames = list(NULL, cols))
lo_e <- findInterval(as.integer(foc_ev$date) - max(REC_WIN) - 1, tN) + 1
hi_e <- findInterval(as.integer(foc_ev$date) + CONC_DAYS, tN)
for (q in seq_len(nrow(foc_ev))) {
  if (hi_e[q] < lo_e[q]) next
  j <- lo_e[q]:hi_e[q]; j <- j[nb$event_ID[j] != foc_ev$event_ID[q]]
  if (!length(j)) next
  la <- foc_ev$lat[[q]]; lo <- foc_ev$lon[[q]]
  dist <- Reduce(pmin, lapply(seq_along(la), function(p) hav(la[p], lo[p], nb$lat[j], nb$lon[j])))
  dt <- as.integer(foc_ev$date[q]) - tN[j]; same <- nb$hazard[j] == foc_ev$hazard[q]; ej <- nb$event_ID[j]
  for (r in RADII) {
    inr <- dist <= r; cc <- inr & abs(dt) <= CONC_DAYS
    ME[q, paste0("conc_same_", CONC_DAYS, "_", r)] <- uniqueN(ej[cc & same])
    ME[q, paste0("conc_diff_", CONC_DAYS, "_", r)] <- uniqueN(ej[cc & !same])
    for (w in REC_WIN) {
      rc <- inr & dt > CONC_DAYS & dt <= w
      ME[q, paste0("rec_same_", w, "_", r)] <- uniqueN(ej[rc & same])
      ME[q, paste0("rec_diff_", w, "_", r)] <- uniqueN(ej[rc & !same])
    }
  }
}
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
evt <- d[foc][, .(Country = Country[1], World.Region = World.Region[1], Year = Year[1], date = date[1],
                  hazard = hazard[1], in_core = in_core[1], epoch = epoch[1],
                  displacement = Internal.Displacements_original[1],   # reported event total
                  n_locations = .N, location_count = location_count[1], fid_single = fid[1],
                  n_locations_listed = n_rows_event[1]), by = event_ID]
evt <- cbind(evt, as.data.table(ME)[match(evt$event_ID, foc_ev$event_ID)])
for (v in cols) set(evt, j = paste0(v, "_band"), value = band(evt[[v]]))

# Long-run record density (proposed robustness control, not part of the main specification):
# distinct in-scope Local records within r km of any of the event's locations over 2008-2023,
# excluding records within 365 days of the event. Captures persistent hazard-proneness and
# sub-national reporting granularity, so recurrence is identified from recent timing.
LR_R <- c(50, 100, 200)
LRM <- matrix(0L, nrow = nrow(foc_ev), ncol = length(LR_R), dimnames = list(NULL, paste0("lr_density_", LR_R)))
for (q in seq_len(nrow(foc_ev))) {
  la <- foc_ev$lat[[q]]; lo <- foc_ev$lon[[q]]
  box <- which(abs(nb$lat - mean(la)) <= diff(range(la)) / 2 + 2.0 & nb$event_ID != foc_ev$event_ID[q] &
               abs(as.integer(nb$date) - as.integer(foc_ev$date[q])) > 365)
  if (!length(box)) next
  dist <- Reduce(pmin, lapply(seq_along(la), function(p) hav(la[p], lo[p], nb$lat[box], nb$lon[box])))
  for (k in seq_along(LR_R)) LRM[q, k] <- uniqueN(nb$event_ID[box][dist <= LR_R[k]])
}
evt <- cbind(evt, as.data.table(LRM)[match(evt$event_ID, foc_ev$event_ID)])
d[, (cols) := NA_integer_]
d[foc, (cols) := as.data.table(M)]

# Reporting density (descriptive; absorbed by country-by-year FE in models)
d[, records_country_year := sum(in_core), by = .(Country, Year)]

# ---- National sample: one row per national Countrywide event ----------------------
nat <- d[in_core == TRUE & national_record == TRUE,
         .(Country, World.Region, Year, date = date[1], hazard = hazard[1], epoch = epoch[1],
           displacement = Internal.Displacements_original[1],      # full event total
           incomplete_geocode = incomplete_geocode[1], location_count = location_count[1]),
         by = event_ID]
allc <- d[in_core == TRUE, .(date = date[1], hazard = hazard[1], Country = Country[1]), by = event_ID]
setkey(allc, Country, date)
nat_hist <- allc[nat, on = .(Country), allow.cartesian = TRUE,
                 .(event_ID = i.event_ID, dt = as.integer(i.date) - as.integer(x.date),
                   same = x.hazard == i.hazard, other = x.event_ID != i.event_ID)]
nat_hist <- nat_hist[other == TRUE,
  .(nat_conc_same = sum(abs(dt) <= CONC_DAYS & same), nat_conc_diff = sum(abs(dt) <= CONC_DAYS & !same),
    nat_rec_same_365 = sum(dt > CONC_DAYS & dt <= 365 & same),
    nat_rec_diff_365 = sum(dt > CONC_DAYS & dt <= 365 & !same)), by = event_ID]
nat <- merge(nat, nat_hist, by = "event_ID", all.x = TRUE)
for (v in grep("^nat_", names(nat), value = TRUE)) set(nat, which(is.na(nat[[v]])), v, 0L)

# ---- Filter summary ----------------------------------------------------------------------
ev <- function(x, label) {
  e <- x[, .(disp = Internal.Displacements_original[1]), by = event_ID]
  data.table(step = label, events = nrow(e), rows = nrow(x), displacement_M = round(sum(e$disp) / 1e6, 2))
}
fs <- rbindlist(list(
  ev(d, "0 All IDMC disaster records 2008-2023"),
  ev(d[in_core == TRUE], paste("1 Core scope:", paste(tolower(CORE), collapse = ", "))),
  ev(d[in_sens == TRUE], "1s Sensitivity-only hazards"),
  ev(d[in_core == TRUE & precision == "Local"], "2a Local-precision records"),
  ev(d[in_core == TRUE & precision == "Local" & geocode_error], "2a-x  of which geocoding errors (outside country or corrupt), excluded"),
  ev(d[in_core == TRUE & precision == "Local" & !geocode_error], "2a Local model: retained Local records"),
  ev(d[in_core == TRUE & precision == "Local" & single_location], "2a-i  of which single-location events"),
  ev(d[in_core == TRUE & national_record], "2b National model: national Countrywide records"),
  ev(d[in_core == TRUE & gstatus == "national_reclass"], "2b-ii  of which reclassified (no in-country Local location)"),
  ev(d[in_core == TRUE & national_record & incomplete_geocode], "2b-i  of which incompletely geocoded (362-type)"),
  ev(d[in_core == TRUE & precision == "Regional"], "2c Regional records (sensitivity)"),
  ev(d[in_core == TRUE & (foreign_name | precision == "Mixed")], "2d Mixed or foreign-name records (to review)")
))
fwrite(fs, file.path(out_dir, "filter-summary.csv"))

# Exposure prevalence among Local core records (primary radius 100 km)
loc <- d[in_core == TRUE & precision == "Local" & !geocode_error]
prev <- rbindlist(lapply(RADII, function(r) data.table(
  radius_km = r,
  conc_same = mean(loc[[paste0("conc_same_30_", r)]] > 0), conc_diff = mean(loc[[paste0("conc_diff_30_", r)]] > 0),
  rec_same_365 = mean(loc[[paste0("rec_same_365_", r)]] > 0), rec_diff_365 = mean(loc[[paste0("rec_diff_365_", r)]] > 0),
  rec_same_365_mean = mean(loc[[paste0("rec_same_365_", r)]]), rec_same_365_p90 = quantile(loc[[paste0("rec_same_365_", r)]], .9))))
fwrite(prev, file.path(out_dir, "exposure-prevalence.csv"))

saveRDS(d, file.path(out_dir, "analysis-sample.rds"))
saveRDS(nat, file.path(out_dir, "national-sample.rds"))
saveRDS(evt, file.path(out_dir, "local-events.rds"))
print(fs); print(prev)
