# 09_megaevent-jackknife.R — within-place sequencing estimate (Fig. 3, B1, PPML, one prior record) re-estimated
# dropping in turn each B1 event above the 99th percentile of local displacement that has exactly one prior
# same-hazard record within 100 km. Output: $OUT_DIR/megaevent-jackknife.csv
suppressPackageStartupMessages({ library(data.table); library(fixest) })
out_dir <- Sys.getenv("OUT_DIR", "build")
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
G <- readRDS(file.path(out_dir, "future-exposure-grid.rds")); d <- readRDS(file.path(out_dir, "analysis-sample.rds"))
first <- d[precision == "Local" & !geocode_error, .(lat = lat[1], lon = lon[1], loc = Location[1]), by = event_ID]
L <- merge(merge(readRDS(file.path(out_dir, "models-stage1.rds"))$local_data, G, by = "event_ID"), first, by = "event_ID")
L[, `:=`(ps = band(rec_same_365_100), pd = band(rec_diff_365_100), fs = band(lead_same_365_100), fd = band(lead_diff_365_100), cell = sprintf("%d_%d", floor(lat), floor(lon)))]
D <- L[complete_365 == TRUE]; q99 <- quantile(L$displacement, .99)
f <- displacement ~ ps + pd + fs + fd + conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water | Country^Year + cell
m <- fepois(f, D, cluster = ~Country, glm.iter = 200); D2 <- D[obs(m)]
ids <- D2[displacement > q99 & ps == "1", event_ID]
J <- rbindlist(lapply(ids, function(e) { mm <- fepois(f, D[event_ID != e], cluster = ~Country, glm.iter = 200)
  data.table(event_ID = e, ps1 = exp(coef(mm)["ps1"]), p = pvalue(mm)["ps1"]) }))
J <- merge(J, D[, .(event_ID, Country, Year, loc, displacement)], by = "event_ID")
fwrite(J[order(ps1)], file.path(out_dir, "megaevent-jackknife.csv"))
cat("threshold", q99, "| events dropped in turn:", nrow(J), "| range", round(min(J$ps1), 2), "-", round(max(J$ps1), 2), "| share p<0.05", round(mean(J$p < 0.05), 2), "\n")
