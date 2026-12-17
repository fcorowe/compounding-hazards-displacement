# 11_geocode-granularity.R — is the recurrence premium an artefact of coarse geocodes?
# Concern raised by the China records: many IDMC "Local" records name only a province or state and are geocoded to
# its centroid. Such records are larger (they aggregate a wider area) and, because successive records of the same
# province share one point, are more likely to have a prior record within 100 km. Proxy for a coarse geocode: the
# point is shared (to ~100 m) by locations of at least K other events of any hazard (K = 5 main; 3 and 10 checked).
# An event is coarse if any of its locations is a coarse point.
# Checks: (i) prevalence and premium by coarseness; (ii) main model and Fig. 3 specs (A1, B1) with a coarse-event
# control; (iii) restricted to non-coarse events.
# Inputs: $OUT_DIR/analysis-sample.rds, $OUT_DIR/models-stage1.rds, $OUT_DIR/future-exposure.rds. Output: $OUT_DIR/geocode-granularity.csv
suppressPackageStartupMessages({ library(data.table); library(fixest) })
out_dir <- Sys.getenv("OUT_DIR", "build")
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
d <- readRDS(file.path(out_dir, "analysis-sample.rds"))
x <- d[in_core == TRUE & precision == "Local" & !geocode_error]
x[, pt := paste(round(lat, 3), round(lon, 3))]
reuse <- x[, .(n_ev = uniqueN(event_ID)), by = pt]
x <- merge(x, reuse, by = "pt")
L <- readRDS(file.path(out_dir, "models-stage1.rds"))$local_data
first <- d[precision == "Local" & !geocode_error, .(lat = lat[1], lon = lon[1]), by = event_ID]
L <- merge(merge(merge(L, readRDS(file.path(out_dir, "future-exposure.rds")), by = "event_ID"), first, by = "event_ID"),
           x[, .(max_reuse = max(n_ev) - 1L), by = event_ID], by = "event_ID")
L[, `:=`(lead_same = band(lead_same_365_100), lead_diff = band(lead_diff_365_100), cell = sprintf("%d_%d", floor(lat), floor(lon)))]
options(width = 200)
ctl <- "conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water"
res <- list()
for (K in c(3L, 5L, 10L)) {
  L[, coarse := as.integer(max_reuse >= K)]
  cat(sprintf("\nK = %d: coarse events %d (%.1f%%), share of displacement %.1f%%; any prior same-hazard: coarse %.2f vs other %.2f; median displacement %s vs %s\n",
      K, sum(L$coarse), 100 * mean(L$coarse), 100 * L[coarse == 1, sum(displacement)] / sum(L$displacement),
      L[coarse == 1, mean(rec_same_365_100 > 0)], L[coarse == 0, mean(rec_same_365_100 > 0)],
      L[coarse == 1, median(displacement)], L[coarse == 0, median(displacement)]))
  sp <- list(Main = list("rec_same + rec_diff", "Country^Year", FALSE), A1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year", TRUE),
             B1 = list("rec_same + rec_diff + lead_same + lead_diff", "Country^Year + cell", TRUE))
  for (v in c("control", "non-coarse only")) for (s in names(sp)) {
    D <- if (sp[[s]][[3]]) L[complete_window == TRUE] else L
    if (v == "non-coarse only") D <- D[coarse == 0]
    rhs <- paste(sp[[s]][[1]], "+", ctl, if (v == "control") "+ coarse" else "")
    for (k in c("PPML", "OLS")) {
      fo <- as.formula(paste(if (k == "PPML") "displacement ~" else "log(displacement) ~", rhs, "|", sp[[s]][[2]]))
      m <- if (k == "PPML") fepois(fo, D, cluster = ~Country, glm.iter = 200) else feols(fo, D, cluster = ~Country)
      ct <- coeftable(m); keep <- grepl("^(rec_same|lead_same|coarse)", rownames(ct))
      res[[length(res) + 1]] <- data.table(K = K, variant = v, spec = s, estimand = k, term = rownames(ct)[keep], est = ct[keep, 1],
                                           se = ct[keep, 2], p = ct[keep, 4], n = nobs(m)) } }
}
R <- rbindlist(res)[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(R, file.path(out_dir, "geocode-granularity.csv"))
print(R[!grepl("5\\+", term), .(K, variant, spec, estimand, term, irr = round(irr, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3), n)], nrows = 300)
