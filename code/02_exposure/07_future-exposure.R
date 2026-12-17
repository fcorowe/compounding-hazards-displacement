# 07_future-exposure.R — future-record (lead) exposure for the falsification test.
# Logic: if the recurrence premium reflects the SEQUENCE of hazards (compounding), records of the same hazard that
# occur AFTER an event cannot raise that event's displacement. If it reflects persistent properties of PLACE
# (exposure, vulnerability, reporting density), future records predict displacement as well as past ones.
# For each Local event (event level), counts distinct in-scope Local records of the same / a different hazard
# within 100 km of any of the event's locations that START 31–365 days AFTER the event (mirror of the recurrence
# window). Right-censoring: events after 31 Dec 2022 have an incomplete future window (data end 31 Dec 2023);
# models using leads restrict to events dated 1 Jan 2009 – 31 Dec 2022, so both windows are complete.
# Inputs : $OUT_DIR/analysis-sample.rds, $OUT_DIR/local-events.rds. Output: $OUT_DIR/future-exposure.rds
suppressPackageStartupMessages(library(data.table))
out_dir <- Sys.getenv("OUT_DIR", "build"); EARTH_KM <- 6371.0088; R0 <- 100; W0 <- 31L; W1 <- 365L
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
out <- data.table(event_ID = foc$event_ID, lead_same_365_100 = 0L, lead_diff_365_100 = 0L)
lo_e <- findInterval(as.integer(foc$date) + W0 - 1, tN) + 1
hi_e <- findInterval(as.integer(foc$date) + W1, tN)
for (q in seq_len(nrow(foc))) {
  if (hi_e[q] < lo_e[q]) next
  j <- lo_e[q]:hi_e[q]; j <- j[nb$event_ID[j] != foc$event_ID[q]]
  if (!length(j)) next
  la <- foc$lat[[q]]; lo <- foc$lon[[q]]
  dist <- Reduce(pmin, lapply(seq_along(la), function(p) hav(la[p], lo[p], nb$lat[j], nb$lon[j])))
  dt <- tN[j] - as.integer(foc$date[q]); same <- nb$hazard[j] == foc$hazard[q]; ej <- nb$event_ID[j]
  k <- dist <= R0 & dt >= W0 & dt <= W1
  set(out, q, "lead_same_365_100", uniqueN(ej[k & same])); set(out, q, "lead_diff_365_100", uniqueN(ej[k & !same]))
}
out[, complete_window := foc$date >= as.IDate("2009-01-01") & foc$date <= as.IDate("2022-12-31")]
saveRDS(out, file.path(out_dir, "future-exposure.rds"))
cat("events:", nrow(out), "| complete windows:", sum(out$complete_window),
    "| share with >=1 future same-hazard record (complete windows):", round(out[complete_window == TRUE, mean(lead_same_365_100 > 0)], 3), "\n")
