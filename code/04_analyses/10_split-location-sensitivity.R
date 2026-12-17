# 10_split-location-sensitivity.R — sensitivity to location strings split inside parentheses.
# IDMC location strings such as "Gansu (Dingxi, Qingyang)" reach the analysis sample as separate rows
# ("Gansu (Dingxi" and "Qingyang)"), and the tail fragments were geocoded without the parent unit, sometimes to a
# homonym far away (e.g. "Rye" for a Southern California fire, 3,936 km off). Flags from the diagnostic in
# split-location-fragments.csv: a tail fragment is suspect when it lies > 300 km from the head fragment.
# Variants: (i) drop suspect tail fragments; (ii) drop all tail fragments (keep heads only). Dropped rows are removed
# from focal footprints and from the neighbour set; prior (31–365 d), concurrent (±30 d) and future (31–365 d)
# counts within 100 km are recomputed; covariates and drought are kept from the main sample. Main model (Fig. 2)
# and the Fig. 3 specifications (A1, B1) re-estimated.
# Inputs: $OUT_DIR/analysis-sample.rds, $OUT_DIR/models-stage1.rds, $OUT_DIR/split-location-fragments.csv
# Output: $OUT_DIR/split-location-sensitivity.csv
suppressPackageStartupMessages({ library(data.table); library(fixest) })
out_dir <- Sys.getenv("OUT_DIR", "build"); EARTH_KM <- 6371.0088; R0 <- 100
hav <- function(lat1, lon1, lat2, lon2) { p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  h <- sin((p2 - p1) / 2)^2 + cos(p1) * cos(p2) * sin((lon2 - lon1) * pi / 360)^2; 2 * EARTH_KM * asin(sqrt(pmin(1, h))) }
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
d  <- readRDS(file.path(out_dir, "analysis-sample.rds"))
L0 <- readRDS(file.path(out_dir, "models-stage1.rds"))$local_data
Fr <- fread(file.path(out_dir, "split-location-fragments.csv"))
counts <- function(drop_rows) {
  nb <- d[in_core == TRUE & precision == "Local" & !geocode_error & !(row_id %in% drop_rows)][order(date)]
  tN <- as.integer(nb$date)
  foc <- nb[event_ID %in% L0$event_ID, .(lat = list(lat), lon = list(lon), date = date[1], hazard = hazard[1]), by = event_ID]
  out <- data.table(event_ID = foc$event_ID, rs = 0L, rd = 0L, cs = 0L, cd = 0L, fs = 0L, fd = 0L)
  lo_e <- findInterval(as.integer(foc$date) - 366, tN) + 1; hi_e <- findInterval(as.integer(foc$date) + 365, tN)
  for (q in seq_len(nrow(foc))) {
    if (hi_e[q] < lo_e[q]) next
    j <- lo_e[q]:hi_e[q]; j <- j[nb$event_ID[j] != foc$event_ID[q]]; if (!length(j)) next
    la <- foc$lat[[q]]; lo <- foc$lon[[q]]
    dist <- Reduce(pmin, lapply(seq_along(la), function(p) hav(la[p], lo[p], nb$lat[j], nb$lon[j])))
    dt <- as.integer(foc$date[q]) - tN[j]; same <- nb$hazard[j] == foc$hazard[q]; ej <- nb$event_ID[j]; inr <- dist <= R0
    pr <- inr & dt > 30 & dt <= 365; cc <- inr & abs(dt) <= 30; fu <- inr & -dt >= 31 & -dt <= 365
    set(out, q, 2:7, list(uniqueN(ej[pr & same]), uniqueN(ej[pr & !same]), uniqueN(ej[cc & same]), uniqueN(ej[cc & !same]),
                          uniqueN(ej[fu & same]), uniqueN(ej[fu & !same])))
  }
  out
}
ctl <- "drought6 + hazard + log_pop + young + old + rdi + urban + water"
first <- d[precision == "Local" & !geocode_error, .(lat = lat[1], lon = lon[1]), by = event_ID]
fx <- readRDS(file.path(out_dir, "future-exposure.rds"))[, .(event_ID, complete_window)]
run <- function(drop_rows, lab) {
  K <- counts(drop_rows)
  D <- merge(L0[, !c("rec_same", "rec_diff", "conc_same", "conc_diff")], K, by = "event_ID")
  D <- merge(merge(D, first, by = "event_ID"), fx, by = "event_ID")
  D[, `:=`(rec_same = band(rs), rec_diff = band(rd), conc_same = band(cs), conc_diff = band(cd), lead_same = band(fs), lead_diff = band(fd),
           cell = sprintf("%d_%d", floor(lat), floor(lon)))]
  sp <- list(Main = list("rec_same + rec_diff", "Country^Year", FALSE), A1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year", TRUE),
             B1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year + cell", TRUE))
  res <- list()
  for (s in names(sp)) { DD <- if (sp[[s]][[3]]) D[complete_window == TRUE] else D
    for (k in c("PPML", "OLS")) {
      fo <- as.formula(paste(if (k == "PPML") "displacement ~" else "log(displacement) ~", sp[[s]][[1]], "+ conc_same + conc_diff +", ctl, "|", sp[[s]][[2]]))
      m <- if (k == "PPML") fepois(fo, DD, cluster = ~Country, glm.iter = 200) else feols(fo, DD, cluster = ~Country)
      ct <- coeftable(m); keep <- grepl("^(rec_same|lead_same)", rownames(ct))
      res[[paste(s, k)]] <- data.table(variant = lab, spec = s, estimand = k, term = rownames(ct)[keep], est = ct[keep, 1], se = ct[keep, 2], p = ct[keep, 4], n = nobs(m)) } }
  cat(lab, ": events with changed prior same-hazard count:", sum(D$rs != D$rec_same_365_100), "\n")
  rbindlist(res)
}
R <- rbindlist(list(run(integer(0), "Recomputed, nothing dropped (check)"),
                    run(Fr[dist_head > 300]$row_id, "Drop tail fragments > 300 km from head"),
                    run(Fr$row_id, "Drop all tail fragments")))
R[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(R, file.path(out_dir, "split-location-sensitivity.csv"))
options(width = 200)
print(R[!grepl("5\\+", term), .(variant, spec, estimand, term, irr = round(irr, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3), n)], nrows = 200)
