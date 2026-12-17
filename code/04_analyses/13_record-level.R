# 13_record-level.R — record-level (location-row) version of the main model and the Fig. 3 tests (SM S10).
# Unit: each Local location row of an in-scope event (17,823 rows); outcome: displacement allocated equally across the
# event's locations (IDMC allocation as in Fig. 1a); exposure histories counted around that location only (script 12,
# record-level counts; neighbours are other events); covariates from the location's own 100 km buffer (script 13,
# replaced by script 17 values for re-geocoded locations); drought SPEI-6 at the location. Future counts recomputed per location. Country-by-year FE; errors
# clustered by country (which nests events). Compared with the event-level estimates.
# Inputs: $DATA_DIR/outputs/events-buffers-geodesic, $OUT_DIR/analysis-sample.rds, $OUT_DIR/cloud-covariates.csv, $OUT_DIR/antecedent-drought-records.rds
# Output: $OUT_DIR/record-level-estimates.csv
suppressPackageStartupMessages({ library(data.table); library(fixest) })
out_dir <- Sys.getenv("OUT_DIR", "build"); R0 <- 100; EARTH_KM <- 6371.0088
hav <- function(lat1, lon1, lat2, lon2) { p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  h <- sin((p2 - p1) / 2)^2 + cos(p1) * cos(p2) * sin((lon2 - lon1) * pi / 360)^2; 2 * EARTH_KM * asin(sqrt(pmin(1, h))) }
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
d <- readRDS(file.path(out_dir, "analysis-sample.rds"))
x <- d[in_core == TRUE & precision == "Local" & !geocode_error][order(date)]
# future counts per location row
tN <- as.integer(x$date); fs <- fd <- integer(nrow(x))
lo_i <- findInterval(tN + 30, tN) + 1; hi_i <- findInterval(tN + 365, tN)
for (i in seq_len(nrow(x))) { if (hi_i[i] < lo_i[i]) next
  j <- lo_i[i]:hi_i[i]; j <- j[x$event_ID[j] != x$event_ID[i]]; if (!length(j)) next
  k <- hav(x$lat[i], x$lon[i], x$lat[j], x$lon[j]) <= R0; same <- x$hazard[j] == x$hazard[i]
  fs[i] <- uniqueN(x$event_ID[j][k & same]); fd[i] <- uniqueN(x$event_ID[j][k & !same]) }
x[, `:=`(lead_same_n = fs, lead_diff_n = fd)]
popmove <- Sys.getenv("DATA_DIR", "restricted")
geo <- fread(file.path(popmove, "outputs/events-buffers-geodesic/events-buffers-geodesic.csv.gz"))
pick <- function(tab, epoch, stem) { out <- rep(NA_real_, nrow(tab))
  for (y in c(2010L, 2015L, 2020L)) { i <- which(epoch == y); v <- sprintf("%s_%d_%d", stem, y, R0)
    if (length(i) && v %in% names(tab)) out[i] <- tab[[v]][i] }
  out }
g <- geo[match(x$fid, geo$fid)]
base <- data.table(fid = x$fid, pop = pick(g, x$epoch, "pop"), young = pick(g, x$epoch, "per_young"), old = pick(g, x$epoch, "per_old"),
                   urban = pick(g, x$epoch, "urban_centre") + pick(g, x$epoch, "urban_dense") + pick(g, x$epoch, "urban_semi_dense"),
                   water = pick(g, x$epoch, "water"), rdi = g[[sprintf("rdi_%d", R0)]])
cc <- fread(file.path(out_dir, "cloud-covariates.csv"))          # re-geocoded and new units (script 17) replace the originals
cc <- cc[!is.na(get(sprintf("pop_%d", R0))) & grepl("^r", unit_id),
         .(fid = as.integer(sub("^r", "", unit_id)), pop = get(sprintf("pop_%d", R0)), young = get(sprintf("per_young_%d", R0)), old = get(sprintf("per_old_%d", R0)),
           urban = get(sprintf("urban_centre_%d", R0)) + get(sprintf("urban_dense_%d", R0)) + get(sprintf("urban_semi_dense_%d", R0)),
           water = get(sprintf("water_%d", R0)), rdi = get(sprintf("rdi_%d", R0)))]
cov <- rbind(base[!(fid %in% cc$fid)], cc[fid %in% x$fid])
x <- merge(x, cov, by = "fid")
dr <- readRDS(file.path(out_dir, "antecedent-drought-records.rds"))[, .(row_id, drought6 = spei06_100_drought)]
x <- merge(x, dr, by = "row_id", all.x = TRUE)
x <- x[is.finite(pop) & pop > 0 & Internal.Displacements > 0]
x[, `:=`(displacement = Internal.Displacements, log_pop = log(pop), hazard = relevel(factor(hazard), ref = "Flood"),
         rec_same = band(rec_same_365_100), rec_diff = band(rec_diff_365_100), conc_same = band(conc_same_30_100), conc_diff = band(conc_diff_30_100),
         lead_same = band(lead_same_n), lead_diff = band(lead_diff_n), cell = sprintf("%d_%d", floor(lat), floor(lon)),
         complete = date >= as.IDate("2009-01-01") & date <= as.IDate("2022-12-31"))]
cat("record-level rows:", nrow(x), "| events:", uniqueN(x$event_ID), "\n")
ctl <- "conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water"
sp <- list(Main = list("rec_same + rec_diff", "Country^Year", FALSE), A1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year", TRUE),
           B1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year + cell", TRUE))
res <- list()
for (s in names(sp)) { D <- if (sp[[s]][[3]]) x[complete == TRUE] else x
  for (k in c("PPML", "OLS")) {
    fo <- as.formula(paste(if (k == "PPML") "displacement ~" else "log(displacement) ~", sp[[s]][[1]], "+", ctl, "|", sp[[s]][[2]]))
    m <- if (k == "PPML") fepois(fo, D, cluster = ~Country, glm.iter = 200) else feols(fo, D, cluster = ~Country)
    ct <- coeftable(m); keep <- grepl("^(rec_same|lead_same)", rownames(ct))
    res[[paste(s, k)]] <- data.table(spec = s, estimand = k, term = rownames(ct)[keep], est = ct[keep, 1], se = ct[keep, 2], p = ct[keep, 4], n = nobs(m)) } }
R <- rbindlist(res)[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(R, file.path(out_dir, "record-level-estimates.csv"))
options(width = 200); print(R[, .(spec, estimand, term, irr = round(irr, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3), n)])
