# 14_date-precision-sensitivity.R — sensitivity of the main model and the concentration/sequencing tests to IDMC date
# reported as sensitivity, including dropping Year-dated records).
# Date accuracy: IDMC's own label (Day, Week, Month, Year, missing) for matched records, from the second geocoding
# audit (data/geocoding/audit2-2026-10-31/date-proposals.csv, column idmc_raw_date_accuracy).
# Variants (counts within 100 km recomputed; covariates as in the main model):
#   Y   Year-dated records removed (as outcomes and as neighbours), plus unlabelled records dated 1 January
#   MN  Month-dated records removed as neighbours only (exposure timing); all events stay as outcomes
#   MO  Month-dated events removed as outcomes only; they still count in other events' histories
#   MB  Month-dated records removed in both roles
# Output: $OUT_DIR/date-precision-sensitivity.csv
suppressPackageStartupMessages({ library(data.table); library(fixest) })
out_dir <- Sys.getenv("OUT_DIR", "build"); acc_file <- Sys.getenv("DATE_ACC"); EARTH_KM <- 6371.0088; R0 <- 100
hav <- function(lat1, lon1, lat2, lon2) { p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  h <- sin((p2 - p1) / 2)^2 + cos(p1) * cos(p2) * sin((lon2 - lon1) * pi / 360)^2; 2 * EARTH_KM * asin(sqrt(pmin(1, h))) }
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
d  <- readRDS(file.path(out_dir, "analysis-sample.rds")); L0 <- readRDS(file.path(out_dir, "models-stage1.rds"))$local_data
nb0 <- d[in_core == TRUE & precision == "Local" & !geocode_error]
acc <- unique(fread(acc_file), by = "event_ID")[, .(event_ID, acc = idmc_raw_date_accuracy)]
ev <- merge(unique(nb0[, .(event_ID, date)], by = "event_ID"), acc, by = "event_ID", all.x = TRUE)
ev[is.na(acc) | acc == "", acc := "missing"]
yr <- ev[acc == "Year" | (acc == "missing" & format(date, "%m-%d") == "01-01"), event_ID]; mo <- ev[acc == "Month", event_ID]
counts <- function(foc_nb, nb) {
  nb <- nb[order(date)]; tN <- as.integer(nb$date)
  foc <- foc_nb[, .(lat = list(lat), lon = list(lon), date = date[1], hazard = hazard[1]), by = event_ID]
  out <- data.table(event_ID = foc$event_ID, rs = 0L, rd = 0L, cs = 0L, cd = 0L, fs = 0L, fd = 0L)
  lo_e <- findInterval(as.integer(foc$date) - 366, tN) + 1; hi_e <- findInterval(as.integer(foc$date) + 365, tN)
  for (q in seq_len(nrow(foc))) { if (hi_e[q] < lo_e[q]) next
    j <- lo_e[q]:hi_e[q]; j <- j[nb$event_ID[j] != foc$event_ID[q]]; if (!length(j)) next
    la <- foc$lat[[q]]; lo <- foc$lon[[q]]
    dist <- Reduce(pmin, lapply(seq_along(la), function(p) hav(la[p], lo[p], nb$lat[j], nb$lon[j])))
    dt <- as.integer(foc$date[q]) - tN[j]; same <- nb$hazard[j] == foc$hazard[q]; ej <- nb$event_ID[j]; inr <- dist <= R0
    pr <- inr & dt > 30 & dt <= 365; cc <- inr & abs(dt) <= 30; fu <- inr & -dt >= 31 & -dt <= 365
    set(out, q, 2:7, list(uniqueN(ej[pr & same]), uniqueN(ej[pr & !same]), uniqueN(ej[cc & same]), uniqueN(ej[cc & !same]), uniqueN(ej[fu & same]), uniqueN(ej[fu & !same]))) }
  out }
first <- nb0[, .(lat1 = lat[1], lon1 = lon[1]), by = event_ID]
fx <- readRDS(file.path(out_dir, "future-exposure.rds"))[, .(event_ID, complete_window)]
ctl <- "drought6 + hazard + log_pop + young + old + rdi + urban + water"
run <- function(focal_ids, nb, lab) {
  K <- counts(nb0[event_ID %in% focal_ids], nb)
  D <- merge(merge(merge(L0[event_ID %in% focal_ids, !c("rec_same", "rec_diff", "conc_same", "conc_diff")], K, by = "event_ID"), first, by = "event_ID"), fx, by = "event_ID")
  D[, `:=`(rec_same = band(rs), rec_diff = band(rd), conc_same = band(cs), conc_diff = band(cd), lead_same = band(fs), lead_diff = band(fd), cell = sprintf("%d_%d", floor(lat1), floor(lon1)))]
  sp <- list(Main = list("rec_same + rec_diff", "Country^Year", FALSE), A1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year", TRUE),
             B1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year + cell", TRUE))
  res <- list()
  for (s in names(sp)) { DD <- if (sp[[s]][[3]]) D[complete_window == TRUE] else D
    for (k in c("PPML", "OLS")) {
      fo <- as.formula(paste(if (k == "PPML") "displacement ~" else "log(displacement) ~", sp[[s]][[1]], "+ conc_same + conc_diff +", ctl, "|", sp[[s]][[2]]))
      m <- if (k == "PPML") fepois(fo, DD, cluster = ~Country, glm.iter = 200) else feols(fo, DD, cluster = ~Country)
      ct <- coeftable(m); keep <- grepl("^(rec_same|lead_same)", rownames(ct))
      res[[paste(s, k)]] <- data.table(variant = lab, spec = s, estimand = k, term = rownames(ct)[keep], est = ct[keep, 1], se = ct[keep, 2], p = ct[keep, 4], n = nobs(m)) } }
  rbindlist(res) }
all_ids <- unique(L0$event_ID)
R <- rbindlist(list(run(all_ids, nb0, "Main (recomputed)"),
                    run(setdiff(all_ids, yr), nb0[!(event_ID %in% yr)], "Y: Year-dated records removed"),
                    run(all_ids, nb0[!(event_ID %in% mo)], "MN: Month-dated removed as neighbours only"),
                    run(setdiff(all_ids, mo), nb0, "MO: Month-dated removed as outcomes only"),
                    run(setdiff(all_ids, mo), nb0[!(event_ID %in% mo)], "MB: Month-dated removed in both roles")))
R[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(R, file.path(out_dir, "date-precision-sensitivity.csv"))
cat("date accuracy of model events:\n"); print(ev[event_ID %in% all_ids, .N, by = acc][order(-N)]); cat("Year-dated removed:", length(intersect(yr, all_ids)), " Month-dated:", length(intersect(mo, all_ids)), "\n")
options(width = 200); print(R[term %in% c("rec_same1", "rec_same2-4", "lead_same1", "lead_same2-4"), .(variant = substr(variant, 1, 3), spec, estimand, term, irr = round(irr, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3), n)], nrows = 200)
