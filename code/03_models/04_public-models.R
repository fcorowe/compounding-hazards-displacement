# Use the restricted exports created by 03_export-analysis.R.
suppressPackageStartupMessages({library(data.table); library(fixest)})
records <- file.path(Sys.getenv("OUT_DIR", "build"), "analysis")
if (!dir.exists(records)) stop("Restricted exports required. See docs/restricted-inputs.md.")
D <- fread(file.path(records, "events.csv"))
L <- D[local_input == TRUE]
E <- fread(file.path(records, "national-episodes.csv"))
N <- D[national_input == TRUE]
band <- function(x) cut(x, c(-1, 0, 1, 4, Inf), labels = c("0","1","2-4","5+"))
N[, `:=`(rec_same = band(nat_rec_same_365), rec_diff = band(nat_rec_diff_365),
         conc_same = band(nat_conc_same), conc_diff = band(nat_conc_diff))]
for (x in list(L, E, N)) {
  x[, hazard := relevel(factor(hazard), ref = "Flood")]
  for (v in c("rec_same","rec_diff","conc_same","conc_diff"))
    set(x, j = v, value = factor(x[[v]], levels = c("0","1","2-4","5+")))
}
local_eq <- displacement ~ rec_same + rec_diff + conc_same + conc_diff + drought6 +
  hazard + log_pop + young + old + rdi + urban + water | Country^Year
national_eq <- displacement ~ rec_same + rec_diff + conc_same + conc_diff +
  drought6_share + hazard + log_gdp + gov_eff | Country + Year
ols_eq <- local_eq
ols_eq[[2]] <- quote(log(displacement))
models <- list(PPML = fepois(local_eq, L, cluster = ~Country),
               logOLS = feols(ols_eq, L, cluster = ~Country),
               "Nat-episode" = fepois(national_eq, E, cluster = ~Country),
               "Nat-record" = fepois(national_eq, N, cluster = ~Country))
stopifnot(identical(which(L$local_fit), obs(models$PPML)),
          identical(which(E$national_fit), obs(models[["Nat-episode"]])))
rows <- rbindlist(lapply(names(models), function(k) {
  t <- coeftable(models[[k]])
  data.table(model = k, term = rownames(t), n = nobs(models[[k]]),
             irr = exp(t[,1]), lo = exp(t[,1] - 1.96*t[,2]),
             hi = exp(t[,1] + 1.96*t[,2]), p = t[,4])
}))
estimates <- rows[grepl("^(rec_|conc_|drought)", term)]
fwrite(estimates, file = "")
