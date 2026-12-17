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
rhs <- "rec_same + rec_diff + conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water | Country^Year"
TERMS <- c("rec_same1", "rec_same2-4", "rec_same5+")
one <- function(D, lab, group) {
  out <- list()
  m1 <- tryCatch(fepois(as.formula(paste("displacement ~", rhs)), D, cluster = ~Country), error = function(e) NULL)
  m2 <- tryCatch(feols(as.formula(paste("log(displacement) ~", rhs)), D, cluster = ~Country), error = function(e) NULL)
  for (k in c("PPML", "OLS")) { m <- if (k == "PPML") m1 else m2; if (is.null(m)) next
    b <- coef(m)[TERMS]; s <- se(m)[TERMS]
    out[[k]] <- data.table(group = group, dropped = lab, estimand = k, term = TERMS, irr = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s), n = nobs(m)) }
  rbindlist(out)
}
res <- list(one(L, "None (main model)", "main"))
cts <- L[, .N, by = Country][order(-N)]$Country
for (c in cts) res[[length(res) + 1]] <- one(L[Country != c], c, "country")
for (r in unique(L$World.Region)) res[[length(res) + 1]] <- one(L[World.Region != r], r, "region")
res[[length(res) + 1]] <- one(L[displacement < max(displacement)], "Largest event", "events")
res[[length(res) + 1]] <- one(L[displacement <= quantile(displacement, 0.99)], "Largest 1% of events", "events")
R <- rbindlist(res); fwrite(R, file.path(out_dir, "influence-estimates.csv"))
