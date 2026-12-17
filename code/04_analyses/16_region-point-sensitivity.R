# Seven Stage 1 Philippine points placed at a Batangas default for numbered-region names (7 Nov 2026).
# Variants: G0 recomputed baseline; G1 drop the 7 points; G2 move them to their named region representative point;
# G3 applies the E2 location changes from script 15 to G2 (85 moved and 74 dropped). Input $R7 = stage1-seven-region-points CSV.
suppressPackageStartupMessages({ library(data.table); library(fixest) })
out_dir <- Sys.getenv("OUT_DIR", "build"); EARTH_KM <- 6371.0088; R0 <- 100
hav <- function(lat1, lon1, lat2, lon2) { p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  h <- sin((p2 - p1) / 2)^2 + cos(p1) * cos(p2) * sin((lon2 - lon1) * pi / 360)^2; 2 * EARTH_KM * asin(sqrt(pmin(1, h))) }
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
d  <- readRDS(file.path(out_dir, "analysis-sample.rds"))
L0 <- readRDS(file.path(out_dir, "models-stage1.rds"))$local_data
status_column <- Sys.getenv("CORRECTION_STATUS_COLUMN", "correction_status")
ce2 <- fread(Sys.getenv("CE"), select = c("source_stage1_fid", status_column))
stopifnot(identical(names(ce2), c("source_stage1_fid", status_column)))
setnames(ce2, c("fid", "st"))
ce  <- ce2[st == "kept_as_correction"]; cu <- ce2[st == "still_uncertain"]
mv <- fread(Sys.getenv("MV"))[status == "kept_as_correction" & stage1_fid %in% ce$fid & !is.na(current_lat),
                              .(fid = stage1_fid, lat_new = current_lat, lon_new = current_lon)]
mv <- unique(mv, by = "fid")
base_nb <- d[in_core == TRUE & precision == "Local" & !geocode_error]
counts <- function(nb, foc_ids) {
  nb <- nb[order(date)]; tN <- as.integer(nb$date)
  foc <- nb[event_ID %in% foc_ids, .(lat = list(lat), lon = list(lon), date = date[1], hazard = hazard[1]), by = event_ID]
  out <- data.table(event_ID = foc$event_ID, rs = 0L, rd = 0L, cs = 0L, cd = 0L, fs = 0L, fd = 0L)
  lo_e <- findInterval(as.integer(foc$date) - 366, tN) + 1; hi_e <- findInterval(as.integer(foc$date) + 365, tN)
  for (q in seq_len(nrow(foc))) {
    if (hi_e[q] < lo_e[q]) next
    j <- lo_e[q]:hi_e[q]; j <- j[nb$event_ID[j] != foc$event_ID[q]]; if (!length(j)) next
    la_ <- foc$lat[[q]]; lo_ <- foc$lon[[q]]
    dist <- Reduce(pmin, lapply(seq_along(la_), function(p) hav(la_[p], lo_[p], nb$lat[j], nb$lon[j])))
    dt <- as.integer(foc$date[q]) - tN[j]; same <- nb$hazard[j] == foc$hazard[q]; ej <- nb$event_ID[j]; inr <- dist <= R0
    pr <- inr & dt > 30 & dt <= 365; cc <- inr & abs(dt) <= 30; fu <- inr & -dt >= 31 & -dt <= 365
    set(out, q, 2:7, list(uniqueN(ej[pr & same]), uniqueN(ej[pr & !same]), uniqueN(ej[cc & same]), uniqueN(ej[cc & !same]),
                          uniqueN(ej[fu & same]), uniqueN(ej[fu & !same]))) }
  out
}
ctl <- "drought6 + hazard + log_pop + young + old + rdi + urban + water"
first_of <- function(nb) nb[, .(lat1 = lat[1], lon1 = lon[1]), by = event_ID]
fx <- readRDS(file.path(out_dir, "future-exposure.rds"))[, .(event_ID, complete_window)]
source("code/04_analyses/location-refits.R")
setFixest_nthreads(1)
setDTthreads(1)
fit_ppml <- location_ppml("G0", "G3", file.path(out_dir, "region-point-refit.csv"))
run <- function(nb, lab) {
  variant_id <- sub(" .*", "", lab)
  K <- counts(nb, L0$event_ID)
  D <- merge(L0[, !c("rec_same", "rec_diff", "conc_same", "conc_diff")], K, by = "event_ID")
  D <- merge(merge(D, first_of(nb), by = "event_ID"), fx, by = "event_ID")
  D[, `:=`(rec_same = band(rs), rec_diff = band(rd), conc_same = band(cs), conc_diff = band(cd), lead_same = band(fs), lead_diff = band(fd),
           cell = sprintf("%d_%d", floor(lat1), floor(lon1)))]
  sp <- list(Main = list("rec_same + rec_diff", "Country^Year", FALSE), A1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year", TRUE),
             B1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year + cell", TRUE))
  res <- list()
  for (s in names(sp)) { DD <- if (sp[[s]][[3]]) D[complete_window == TRUE] else D
    for (k in c("PPML", "OLS")) {
      fo <- as.formula(paste(if (k == "PPML") "displacement ~" else "log(displacement) ~", sp[[s]][[1]], "+ conc_same + conc_diff +", ctl, "|", sp[[s]][[2]]))
      m <- if (k == "PPML") fit_ppml(fo, DD, s, variant_id) else feols(fo, DD, cluster = ~Country)
      ct <- coeftable(m); keep <- grepl("^(rec_same|lead_same)", rownames(ct))
      res[[paste(s, k)]] <- data.table(variant = lab, spec = s, estimand = k, term = rownames(ct)[keep], est = ct[keep, 1], se = ct[keep, 2], p = ct[keep, 4], n = nobs(m)) } }
  cat(sprintf("%s: focal events %d; prior same-hazard count changed for %d events\n", lab, nrow(D), sum(D$rs != D$rec_same_365_100)))
  rbindlist(res)
}
r7 <- fread(Sys.getenv("R7"))[, .(fid, lat_new = region_representative_lat, lon_new = region_representative_lon)]
cat("seven points in local neighbour set:", sum(base_nb$fid %in% r7$fid), "| events:", uniqueN(base_nb[fid %in% r7$fid, event_ID]), "\n")
g0 <- copy(base_nb)
g1 <- base_nb[!fid %in% r7$fid]
g2 <- copy(base_nb); g2[r7, on = "fid", `:=`(lat = i.lat_new, lon = i.lon_new)]
g3 <- copy(g2); g3[mv, on = "fid", `:=`(lat = i.lat_new, lon = i.lon_new)]; g3 <- g3[!(fid %in% ce$fid & !fid %in% mv$fid)]
R <- rbindlist(list(run(g0, "G0 main (recomputed)"), run(g1, "G1 drop 7 region points"),
                    run(g2, "G2 move 7 to named region"), run(g3, "G3 G2 plus confirmed location corrections")))
R[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(R, file.path(out_dir, "region-point-sensitivity.csv"))
options(width = 200); print(R[term %in% c("rec_same1", "rec_same2-4", "rec_same5+", "lead_same1", "lead_same2-4"), .(variant, spec, estimand, term, irr = round(irr, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3), n)], nrows = 200)
