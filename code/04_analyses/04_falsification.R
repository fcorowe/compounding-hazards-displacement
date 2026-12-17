suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(fixest)
  library(scales)
})
out_dir <- Sys.getenv("OUT_DIR", "build")
source("code/05_figures/fig-style.R")
source("code/04_analyses/figure-data.R")
L <- readRDS(file.path(out_dir, "models-stage1.rds"))$local_data
L <- merge(L, readRDS(file.path(out_dir, "future-exposure.rds")), by = "event_ID")
d <- readRDS(file.path(out_dir, "analysis-sample.rds"))
first <- d[precision == "Local" & !geocode_error, .(lat = lat[1], lon = lon[1]), by = event_ID]
L <- merge(L, first, by = "event_ID")
L[, cell := sprintf("%d_%d", floor(lat), floor(lon))]
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
L[, `:=`(lead_same = band(lead_same_365_100), lead_diff = band(lead_diff_365_100),
         any_prior = as.integer(rec_same_365_100 > 0), any_future = as.integer(lead_same_365_100 > 0))]
ctl <- "conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water"
fit <- function(rhs, D, fe = "Country^Year") list(
  PPML = fepois(as.formula(paste("displacement ~", rhs, "+", ctl, "|", fe)), D, cluster = ~Country),
  OLS  = feols(as.formula(paste("log(displacement) ~", rhs, "+", ctl, "|", fe)), D, cluster = ~Country))
C <- L[complete_window == TRUE]
specs <- list(
  A0 = list(rhs = "rec_same + rec_diff", D = C, fe = "Country^Year", lab = "Prior only (2009–2022)"),
  A1 = list(rhs = "rec_same + rec_diff + lead_same + lead_diff", D = C, fe = "Country^Year", lab = "Prior and future (2009–2022)"),
  A2 = list(rhs = "any_prior * any_future + rec_diff + lead_diff", D = C, fe = "Country^Year", lab = "Prior x future indicators (2009–2022)"),
  B0 = list(rhs = "rec_same + rec_diff", D = L, fe = "Country^Year + cell", lab = "Place FE, prior only (all years)"),
  B1 = list(rhs = "rec_same + rec_diff + lead_same + lead_diff", D = C, fe = "Country^Year + cell", lab = "Place FE, prior and future (2009–2022)"))
res <- list()
for (s in names(specs)) {
  sp <- specs[[s]]; ms <- fit(sp$rhs, sp$D, sp$fe)
  for (k in names(ms)) { ct <- coeftable(ms[[k]]); keep <- grepl("^rec_same|^lead_same|any_prior|any_future", rownames(ct))
    res[[paste(s, k)]] <- data.table(spec = s, label = sp$lab, estimand = k, term = rownames(ct)[keep], est = ct[keep, 1], se = ct[keep, 2],
                                     p = ct[keep, 4], n = nobs(ms[[k]])) }
}
R <- rbindlist(res)
R[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(R, file.path(out_dir, "falsification-estimates.csv"))
