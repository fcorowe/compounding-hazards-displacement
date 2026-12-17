suppressPackageStartupMessages({library(data.table); library(fixest)})
out_dir <- Sys.getenv("OUT_DIR", "build")
PART <- Sys.getenv("PART", "variants")
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
G <- readRDS(file.path(out_dir, "future-exposure-grid.rds"))
d <- readRDS(file.path(out_dir, "analysis-sample.rds"))
first <- d[precision == "Local" & !geocode_error, .(lat = lat[1], lon = lon[1]), by = event_ID]
prep <- function(f, r = 100, w = 365) {
  L <- merge(merge(readRDS(file.path(out_dir, f))$local_data, G, by = "event_ID"), first, by = "event_ID")
  L[, `:=`(ps = band(get(sprintf("rec_same_%d_%d", w, r))), pd = band(get(sprintf("rec_diff_%d_%d", w, r))),
           fs = band(get(sprintf("lead_same_%d_%d", w, r))), fd = band(get(sprintf("lead_diff_%d_%d", w, r))),
           complete = get(sprintf("complete_%d", w)),
           cell = sprintf("%d_%d", floor(lat), floor(lon)), cell05 = sprintf("%d_%d", floor(lat * 2), floor(lon * 2)),
           cell2 = sprintf("%d_%d", floor(lat / 2), floor(lon / 2)))]
  L
}
ctl <- "conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water"
SPECS <- list(A1 = list(rhs = "ps + pd + fs + fd", fe = "Country^Year", comp = TRUE),
              B1 = list(rhs = "ps + pd + fs + fd", fe = "Country^Year + CELL", comp = TRUE),
              B0 = list(rhs = "ps + pd", fe = "Country^Year + CELL", comp = FALSE))
est <- function(L, variant, group = "variant", cellvar = "cell", specs = names(SPECS)) {
  out <- list()
  for (s in specs) { sp <- SPECS[[s]]; D <- if (sp$comp) L[complete == TRUE] else L
    fe <- sub("CELL", cellvar, sp$fe)
    for (k in c("PPML", "OLS")) {
      fo <- as.formula(paste(if (k == "PPML") "displacement ~" else "log(displacement) ~", sp$rhs, "+", ctl, "|", fe))
      m <- tryCatch(if (k == "PPML") fepois(fo, D, cluster = ~Country, glm.iter = 200) else feols(fo, D, cluster = ~Country), error = function(e) NULL)
      if (is.null(m)) next
      ct <- coeftable(m); keep <- grepl("^(ps|fs)", rownames(ct))
      out[[paste(s, k)]] <- data.table(group = group, variant = variant, spec = s, estimand = k, term = rownames(ct)[keep],
                                       est = ct[keep, 1], se = ct[keep, 2], p = ct[keep, 4], n = nobs(m)) } }
  rbindlist(out)
}
L <- prep("models-stage1.rds")
options(width = 200)
if (PART == "variants") {
  res <- list(est(L, "Main"))
  res[[length(res) + 1]] <- est(L[displacement < max(displacement)], "Without largest event")
  res[[length(res) + 1]] <- est(L[displacement <= quantile(displacement, 0.99)], "Without largest 1%")
  for (rg in sort(unique(L$World.Region))) res[[length(res) + 1]] <- est(L[World.Region != rg], paste("Without", rg), "region")
  res[[length(res) + 1]] <- est(prep("models-stage1-r50.rds", r = 50), "Radius 50 km")
  res[[length(res) + 1]] <- est(prep("models-stage1-r200.rds", r = 200), "Radius 200 km")
  res[[length(res) + 1]] <- est(prep("models-stage1.rds", w = 730), "Window 31–730 days")
  res[[length(res) + 1]] <- est(L, "Place cell 0.5°", cellvar = "cell05")
  res[[length(res) + 1]] <- est(L, "Place cell 2°", cellvar = "cell2")
  R <- rbindlist(res, fill = TRUE)
  R[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
  fwrite(R, file.path(out_dir, "compounding-checks.csv"))
  print(R[term %in% c("ps1", "ps2-4", "fs1", "fs2-4"),
          .(variant, spec, estimand, term, irr = round(irr, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3), n)], nrows = 500)
}
if (PART == "loco") {
  f <- file.path(out_dir, "compounding-checks-loco.csv"); done <- if (file.exists(f)) unique(fread(f)$variant) else character(0)
  for (c in setdiff(L[complete == TRUE, .N, by = Country][order(-N)]$Country, done)) {
    r <- est(L[Country != c], c, "country", specs = "B1")[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
    fwrite(r, f, append = file.exists(f)) }
  R <- fread(f)
  print(R[term %in% c("ps1", "ps2-4", "fs1", "fs2-4"),
          .(min = round(min(irr), 2), max = round(max(irr), 2), share_p05 = round(mean(p < 0.05), 3), min_c = variant[which.min(irr)],
            max_c = variant[which.max(irr)], n_countries = .N), by = .(estimand, term)])
}
if (PART == "monitor") {
# Part B: monitoring check ----------------------------------------------------------------------------------------
C <- L[complete == TRUE]
C[, `:=`(fut_same = lead_same_365_100, fut_diff = lead_diff_365_100, fut_any = lead_same_365_100 + lead_diff_365_100,
         pri_same = rec_same_365_100, pri_diff = rec_diff_365_100, pri_any = rec_same_365_100 + rec_diff_365_100, logD = log(displacement))]
C[, top1 := as.integer(displacement > quantile(displacement, 0.99))]
mres <- list()
for (fe in c("Country^Year", "Country^Year + cell")) for (y in c("fut_any", "fut_same", "fut_diff", "pri_any", "pri_same", "pri_diff")) {
  oth <- if (grepl("^fut", y)) sub("fut", "pri", y) else sub("pri", "fut", y)
  for (x in c("logD", "top1")) {
    m <- fepois(as.formula(paste(y, "~", x, "+ log1p(", oth, ") + hazard + log_pop + young + old + rdi + urban + water |", fe)), C, cluster = ~Country, glm.iter = 200)
    ct <- coeftable(m)[x, ]
    mres[[length(mres) + 1]] <- data.table(outcome = y, size = x, fe = fe, est = ct[1], se = ct[2], p = ct[4], n = nobs(m),
                                           mean_y = mean(C[[y]])) } }
M <- rbindlist(mres)[, `:=`(ratio = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(M, file.path(out_dir, "monitoring-check.csv"))
cat("\nMonitoring check (ratio per log-unit of displacement, or top 1% vs rest):\n")
print(M[, .(outcome, size, fe, ratio = round(ratio, 3), lo = round(lo, 3), hi = round(hi, 3), p = round(p, 3), n, mean_y = round(mean_y, 2))])
cat("\nDescriptive: mean records before / after, top 1% vs rest (events 2009–2022):\n")
print(C[, .(n = .N, prior_same = mean(pri_same), future_same = mean(fut_same), prior_any = mean(pri_any), future_any = mean(fut_any)), by = top1])

}
