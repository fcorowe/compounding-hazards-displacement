# 06_decay-exposure.R — distance–time decay of exposure history.
# For each Local event (event level), counts distinct prior in-scope Local records of the same and of a
# different hazard type by distance ring from the event's nearest location and by lag before the event:
#   rings: 0–50, 50–100, 100–200 km;  lags: 31–90, 91–180, 181–365, 366–730 days.
# A neighbouring record is placed in the ring of its nearest location to any of the event's locations, so each
# record counts once. Same neighbour set as script 12 (in-scope Local records, geocoding errors excluded).
# Inputs : $OUT_DIR/analysis-sample.rds, $OUT_DIR/local-events.rds.  Output: $OUT_DIR/decay-exposure.rds (one row per event)
suppressPackageStartupMessages(library(data.table))
out_dir <- Sys.getenv("OUT_DIR", "build"); EARTH_KM <- 6371.0088
RING <- c(0, 50, 100, 200); LAG <- c(30, 90, 180, 365, 730)
hav <- function(lat1, lon1, lat2, lon2) {
  p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  h <- sin((p2 - p1) / 2)^2 + cos(p1) * cos(p2) * sin((lon2 - lon1) * pi / 360)^2
  2 * EARTH_KM * asin(sqrt(pmin(1, h)))
}
d   <- readRDS(file.path(out_dir, "analysis-sample.rds"))
evt <- readRDS(file.path(out_dir, "local-events.rds"))[in_core == TRUE]
nb  <- d[in_core == TRUE & precision == "Local" & !geocode_error][order(date)]
tN  <- as.integer(nb$date)
foc <- d[event_ID %in% evt$event_ID & precision == "Local" & !geocode_error,
         .(lat = list(lat), lon = list(lon), date = date[1], hazard = hazard[1]), by = event_ID]
rl <- c(outer(paste0("r", RING[-1]), paste0("l", LAG[-1]), paste, sep = "_"))
cols <- c(paste0("dec_same_", rl), paste0("dec_diff_", rl))
M <- matrix(0L, nrow(foc), length(cols), dimnames = list(NULL, cols))
lo_e <- findInterval(as.integer(foc$date) - max(LAG) - 1, tN) + 1
hi_e <- findInterval(as.integer(foc$date) - min(LAG) - 1, tN)
for (q in seq_len(nrow(foc))) {
  if (hi_e[q] < lo_e[q]) next
  j <- lo_e[q]:hi_e[q]; j <- j[nb$event_ID[j] != foc$event_ID[q]]
  if (!length(j)) next
  la <- foc$lat[[q]]; lo <- foc$lon[[q]]
  dist <- Reduce(pmin, lapply(seq_along(la), function(p) hav(la[p], lo[p], nb$lat[j], nb$lon[j])))
  x <- data.table(e = nb$event_ID[j], dist = dist, dt = as.integer(foc$date[q]) - tN[j], same = nb$hazard[j] == foc$hazard[q])
  x <- x[dt > min(LAG) & dt <= max(LAG) & dist <= max(RING), .(dist = min(dist), dt = dt[1], same = same[1]), by = e]
  if (!nrow(x)) next
  x[, `:=`(ring = RING[-1][findInterval(dist, RING, left.open = TRUE, rightmost.closed = TRUE)],
           lag = LAG[-1][findInterval(dt, LAG, left.open = TRUE)])]
  tab <- x[, .N, by = .(ring, lag, same)]
  M[q, sprintf("dec_%s_r%d_l%d", fifelse(tab$same, "same", "diff"), tab$ring, tab$lag)] <- tab$N
}
out <- cbind(foc[, .(event_ID)], as.data.table(M))
saveRDS(out, file.path(out_dir, "decay-exposure.rds"))
cat("events:", nrow(out), "\nshare with >=1 prior same-hazard record, by ring x lag:\n")
print(round(sapply(out[, grep("dec_same", names(out)), with = FALSE], function(v) mean(v > 0)), 3))
