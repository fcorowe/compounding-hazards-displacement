# 08_future-exposure-grid.R — future-record (lead) counts on a radius × window grid.
# Extends 12i (100 km, 31–365 days) to radii 50, 100, 200 km and windows 31–365 and 31–730 days, so the
# compounding-versus-concentration tests (script 26) can be re-run under the same choices as the specification curve.
# Same logic as 12i: distinct in-scope Local records of the same / a different hazard within R km of any of the
# event's locations that START W0–W1 days AFTER the event. complete_365: events 2009–2022; complete_730: events
# 2010–2021 (both the prior and the future window lie inside the 2008–2023 record).
# Inputs : $OUT_DIR/analysis-sample.rds, $OUT_DIR/local-events.rds. Output: $OUT_DIR/future-exposure-grid.rds
suppressPackageStartupMessages(library(data.table))
out_dir <- Sys.getenv("OUT_DIR", "build"); EARTH_KM <- 6371.0088; RADII <- c(50, 100, 200); WINS <- c(365L, 730L); W0 <- 31L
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
cols <- as.vector(outer(c("same", "diff"), outer(WINS, RADII, paste, sep = "_"), function(a, b) paste0("lead_", a, "_", b)))
out <- data.table(event_ID = foc$event_ID); for (cc in cols) set(out, j = cc, value = 0L)
lo_e <- findInterval(as.integer(foc$date) + W0 - 1, tN) + 1
hi_e <- findInterval(as.integer(foc$date) + max(WINS), tN)
for (q in seq_len(nrow(foc))) {
  if (hi_e[q] < lo_e[q]) next
  j <- lo_e[q]:hi_e[q]; j <- j[nb$event_ID[j] != foc$event_ID[q]]
  if (!length(j)) next
  la <- foc$lat[[q]]; lo <- foc$lon[[q]]
  dist <- Reduce(pmin, lapply(seq_along(la), function(p) hav(la[p], lo[p], nb$lat[j], nb$lon[j])))
  dt <- tN[j] - as.integer(foc$date[q]); same <- nb$hazard[j] == foc$hazard[q]; ej <- nb$event_ID[j]
  for (w in WINS) for (r in RADII) {
    k <- dist <= r & dt >= W0 & dt <= w
    set(out, q, sprintf("lead_same_%d_%d", w, r), uniqueN(ej[k & same]))
    set(out, q, sprintf("lead_diff_%d_%d", w, r), uniqueN(ej[k & !same]))
  }
}
out[, `:=`(complete_365 = foc$date >= as.IDate("2009-01-01") & foc$date <= as.IDate("2022-12-31"),
           complete_730 = foc$date >= as.IDate("2010-01-01") & foc$date <= as.IDate("2021-12-31"))]
chk <- merge(out, readRDS(file.path(out_dir, "future-exposure.rds")), by = "event_ID")
stopifnot(all(chk$lead_same_365_100.x == chk$lead_same_365_100.y), all(chk$lead_diff_365_100.x == chk$lead_diff_365_100.y))
saveRDS(out, file.path(out_dir, "future-exposure-grid.rds"))
cat("events:", nrow(out), "| complete 365:", sum(out$complete_365), "| complete 730:", sum(out$complete_730), "| matches 12i at 100 km/365 d\n")
