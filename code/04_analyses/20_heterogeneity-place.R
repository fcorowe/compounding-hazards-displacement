# Stage 1 heterogeneity with place fixed effects.
# Re-estimates the Fig. 4b–c heterogeneity models of script 20 (any preceding same-/different-type hazard,
# 100 km, 31–365 days, interacted with hazard type or world region; same controls; country-by-year FE;
# country-clustered SEs) with 1° place-cell fixed effects added (cell of the focal hazard's first Local location,
# as in script 26). Prior-only specification on all years (as script 20 and B0 in script 26).
# Inputs : $OUT_DIR/models-stage1.rds (script 16), $OUT_DIR/analysis-sample.rds (script 12)
# Output : $RES/heterogeneity-place-estimates.csv, $RES/fit-status.csv, $RES/session-info.txt
#          LANG=C.UTF-8 Rscript code/04_analyses/20_heterogeneity-place.R
suppressPackageStartupMessages({ library(data.table); library(fixest) })
out_dir <- Sys.getenv("OUT_DIR", "build"); res_dir <- Sys.getenv("RES", file.path(Sys.getenv("OUT_DIR"), "coauthor/task-c"))
stopifnot(nzchar(out_dir)); dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

L <- readRDS(file.path(out_dir, "models-stage1.rds"))$local_data
d <- readRDS(file.path(out_dir, "analysis-sample.rds"))
first <- d[precision == "Local" & !geocode_error, .(lat = lat[1], lon = lon[1]), by = event_ID]
L <- merge(L, first, by = "event_ID")
L[, `:=`(any_same = as.integer(rec_same_365_100 > 0), any_diff = as.integer(rec_diff_365_100 > 0),
         cell = sprintf("%d_%d", floor(lat), floor(lon)),
         region = factor(World.Region, levels = c("East Asia & Pacific", "The Americas", "Sub-Saharan Africa", "South Asia",
                                                  "Europe & Central Asia", "Middle East & North Africa")),
         hz = factor(as.character(hazard), levels = c("Flood", "Storm", "Landslide", "Wildfire", "Extreme temperature")))]
ctrl <- "conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water"
fes  <- c(country_year = "Country^Year", country_year_cell = "Country^Year + cell")

fit1 <- function(rhs, fe, est) {
  lhs <- if (est == "PPML") "displacement" else "log(displacement)"
  f <- as.formula(paste(lhs, "~", rhs, "+", ctrl, "|", fe))
  if (est == "PPML") fepois(f, L, cluster = ~Country) else feols(f, L, cluster = ~Country)
}
res <- list(); st <- list()
for (m in c("hazard", "region")) {
  rhs <- if (m == "hazard") "i(hz, any_same) + i(hz, any_diff)" else "i(region, any_same) + i(region, any_diff)"
  key <- if (m == "hazard") "^hz::" else "^region::"
  for (fk in names(fes)) for (e in c("PPML", "OLS")) {
    mod <- fit1(rhs, fes[[fk]], e)
    conv <- if (e == "PPML") isTRUE(mod$convStatus) else TRUE
    st[[length(st) + 1]] <- data.table(model = m, fe = fk, estimand = e, n = nobs(mod), converged = conv,
                                       iterations = if (e == "PPML") mod$iterations else NA_integer_,
                                       n_cells = if (grepl("cell", fk)) uniqueN(L[obs(mod), cell]) else NA_integer_)
    ct <- coeftable(mod); ct <- ct[grepl(key, rownames(ct)), , drop = FALSE]
    res[[length(res) + 1]] <- data.table(model = m, fe = fk, estimand = e, term = rownames(ct),
      group = sub(paste0(key, "(.*):any_(same|diff)$"), "\\1", rownames(ct)), type = sub(".*:any_", "", rownames(ct)),
      est = ct[, 1], se = ct[, 2], p = ct[, 4], converged = conv)
  }
}
R <- rbindlist(res)[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
R[converged == FALSE, `:=`(irr = NA_real_, lo = NA_real_, hi = NA_real_)]   # non-converged PPML reported as NE
fwrite(R, file.path(res_dir, "heterogeneity-place-estimates.csv")); fwrite(rbindlist(st), file.path(res_dir, "fit-status.csv"))
writeLines(capture.output(sessionInfo()), file.path(res_dir, "session-info.txt"))
print(R[type == "same", .(model, fe, estimand, group, irr = round(irr, 2), lo = round(lo, 2), hi = round(hi, 2), p = round(p, 3))], nrows = 100)
print(rbindlist(st))
