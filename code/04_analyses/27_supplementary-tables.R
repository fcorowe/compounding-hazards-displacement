# Derived summaries for S4–7 and S11. Keep separate from byte-preserved result tables.
suppressPackageStartupMessages({library(fixest); library(data.table)})
root <- Sys.getenv("OUT_DIR", "build")
M <- readRDS(file.path(root, "models-stage1.rds"))
L <- M$local_data
d <- readRDS(file.path(root, "analysis-sample.rds"))
folder <- "data/analysis"
write_summary <- function(x, name) fwrite(x, file.path(folder, paste0(name, ".csv")))
cosine <- d[in_core & precision == "Local", cos(lat*pi/180)]
write_summary(data.table(n = length(cosine), median = median(cosine), p10 = quantile(cosine,.1),
                         below_08 = mean(cosine < .8)), "latitude")
indicators <- c("rec_same_90","rec_same_365","rec_same_730","rec_diff_365","conc_same_30","conc_diff_30")
write_summary(rbindlist(lapply(indicators, function(x) {
  r <- c(50,100,200,300)
  data.table(indicator = x, radius_km = r, pct = sapply(r, function(k) mean(L[[paste(x,k,sep="_")]] > 0)*100))
})), "exposure")
write_summary(L[, .(n = .N, observed = sum(!is.na(drought6)), drought_pct = 100*mean(drought6,na.rm=TRUE)),
                by = hazard], "drought")
rhs <- log(displacement) ~ rec_same + rec_diff + conc_same + conc_diff + drought6 +
  hazard + log_pop + young + old + rdi + urban + water | Country^Year
models <- list(local = M$local, logOLS = feols(rhs, L, cluster = ~Country),
               episodes = M$national, records = M$national_records)
write_summary(rbindlist(lapply(names(models), function(k) {
  mod <- models[[k]]
  t <- coeftable(mod)
  data.table(model = k, term = rownames(t), n = nobs(mod), irr = exp(t[,1]),
             lo = exp(t[,1]-1.96*t[,2]), hi = exp(t[,1]+1.96*t[,2]),
             r2 = as.numeric(r2(mod, if (k == "logOLS") "wr2" else "pr2")))
})), "full-models")
V <- L[, .(young,old,rdi,urban,rural,edu_index,hc_logmin,log_pop)]
write_summary(rbindlist(lapply(names(V), function(k) {
  x <- V[[k]]
  data.table(variable = k, n = sum(is.finite(x)), p02 = quantile(x,.02,na.rm=TRUE),
             p50 = median(x,na.rm=TRUE), p98 = quantile(x,.98,na.rm=TRUE))
})), "proxies")
write_summary(as.data.table(cor(V, use = "pairwise.complete.obs"), keep.rownames = "variable"), "correlations")
