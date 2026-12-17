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
L <- merge(L, readRDS(file.path(out_dir, "decay-exposure.rds")), by = "event_ID")
L[, `:=`(any_same = as.integer(rec_same_365_100 > 0), any_diff = as.integer(rec_diff_365_100 > 0),
         region = factor(World.Region, levels = c("East Asia & Pacific", "The Americas", "Sub-Saharan Africa", "South Asia",
                                                  "Europe & Central Asia", "Middle East & North Africa")),
         hz = factor(as.character(hazard), levels = c("Flood", "Storm", "Landslide", "Wildfire", "Extreme temperature")))]
ctrl <- "conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water | Country^Year"
fit <- function(rhs, cl = ~Country) {
  f_p <- as.formula(paste("displacement ~", rhs, "+", ctrl)); f_o <- as.formula(paste("log(displacement) ~", rhs, "+", ctrl))
  list(PPML = fepois(f_p, L, cluster = cl), OLS = feols(f_o, L, cluster = cl))
}
tidy <- function(ms, keep) rbindlist(lapply(names(ms), function(k) { ct <- coeftable(ms[[k]]); ct <- ct[grepl(keep, rownames(ct)), , drop = FALSE]
  data.table(estimand = k, term = rownames(ct), est = ct[, 1], se = ct[, 2], p = ct[, 4]) }))
m_hz  <- fit("i(hz, any_same) + i(hz, any_diff)")
m_reg <- fit("i(region, any_same) + i(region, any_diff)")
dec_s <- grep("^dec_same_", names(L), value = TRUE); dec_d <- grep("^dec_diff_", names(L), value = TRUE)
for (v in c(dec_s, dec_d)) set(L, j = paste0("I_", v), value = as.integer(L[[v]] > 0))
m_dec <- fit(paste(paste0("I_", c(dec_s, dec_d)), collapse = " + "))

th_hz  <- tidy(m_hz, "^hz::");   th_hz[, `:=`(group = sub("^hz::(.*):any_(same|diff)$", "\\1", term), type = sub(".*:any_", "", term))]
th_reg <- tidy(m_reg, "^region::"); th_reg[, `:=`(group = sub("^region::(.*):any_(same|diff)$", "\\1", term), type = sub(".*:any_", "", term))]
th_dec <- tidy(m_dec, "^I_dec_");  th_dec[, `:=`(type = sub("I_dec_(same|diff)_.*", "\\1", term),
                                               ring = as.integer(sub(".*_r(\\d+)_l.*", "\\1", term)), lag = as.integer(sub(".*_l(\\d+)$", "\\1", term)))]
EST2 <- c(PPML = "Total displacement (PPML)", OLS = "Typical displacement (OLS)")
ESTC <- setNames(unname(EST), EST2)
for (x in list(th_hz, th_reg, th_dec)) x[, `:=`(estimand = factor(EST2[estimand], levels = EST2), irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]

# number of events with a prior same-hazard record, for labels
n_hz  <- L[, .(n = .N, k = sum(any_same)), by = .(group = as.character(hz))]
n_reg <- L[, .(n = .N, k = sum(any_same)), by = .(group = as.character(region))]
# ---- country heterogeneity (SM) -------------------------------------------------------------------------
big <- L[, .N, by = Country][N >= 250, Country]
L[, cgroup := factor(fifelse(Country %in% big, Country, "Other countries"), levels = c(sort(big), "Other countries"))]
# a country-specific coefficient is identified within a single country cluster, so country-clustered errors are
# not valid for it; errors are clustered by country-year instead
m_cty <- fit("i(cgroup, any_same) + any_diff", cl = ~Country^Year)
tc <- tidy(m_cty, "^cgroup::"); tc[, group := sub("^cgroup::(.*):any_same$", "\\1", term)]
dl <- function(b, s) { w <- 1 / s^2; mu <- sum(w * b) / sum(w); Q <- sum(w * (b - mu)^2); k <- length(b)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))); ws <- 1 / (s^2 + tau2); mu_re <- sum(ws * b) / sum(ws)
  B <- s^2 / (s^2 + tau2); list(shr = B * mu_re + (1 - B) * b, se = sqrt((1 - B) * s^2 + B^2 / sum(ws)), mu = mu_re, tau2 = tau2) }
tc[, `:=`(shr = NA_real_, shr_se = NA_real_)]
for (e in unique(tc$estimand)) { i <- tc$estimand == e & tc$group != "Other countries"; r <- dl(tc$est[i], tc$se[i])
  tc[i, `:=`(shr = r$shr, shr_se = r$se)]; cat(e, ": random-effects mean ratio", round(exp(r$mu), 3), "tau", round(sqrt(r$tau2), 3), "\n") }
tc[, n := L[, .N, by = .(group = as.character(cgroup))][match(tc$group, group), N]]
cp <- rbind(tc[, .(estimand, group, n, kind = "Country estimate", irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))],
            tc[group != "Other countries", .(estimand, group, n, kind = "Shrunk towards the mean", irr = exp(shr), lo = exp(shr - 1.96 * shr_se), hi = exp(shr + 1.96 * shr_se))])
est <- rbind(th_hz[, .(model = "hazard", estimand, group, type, irr, lo, hi, p)], th_reg[, .(model = "region", estimand, group, type, irr, lo, hi, p)],
             th_dec[, .(model = "decay", estimand, group = sprintf("r%d_l%d", ring, lag), type, irr, lo, hi, p)],
             tc[, .(model = "country", estimand = EST2[estimand], group, type = "same", irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p)], fill = TRUE)
fwrite(est, file.path(out_dir, "heterogeneity-estimates.csv"))

put("fig4", "hazards", th_hz[type == "same", .(group, estimand, irr, lo, hi, type)])
put("fig4", "regions", th_reg[type == "same", .(group, estimand, irr, lo, hi, type)])
put("fig4", "distance", th_dec[type == "same", .(ring, lag, estimand, irr, lo, hi, type)])
put("fig4", "hazard-counts", n_hz)
put("fig4", "region-counts", n_reg[match(levels(L$region), group)])
put("figS-country", "estimates", cp)
