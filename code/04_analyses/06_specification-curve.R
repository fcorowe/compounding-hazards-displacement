suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(fixest)
  library(scales)
})
out_dir <- Sys.getenv("OUT_DIR", "build")
source("code/05_figures/fig-style.R")
source("code/04_analyses/figure-data.R")
without_temperature_dir <- file.path(out_dir, "without-temperature")
M <- list(radius = "100 km", window = "31–365 days", drought = "SPEI-6", sample = "Main", form = "Bands", density = "No", fe = "Country × year", cluster = "Country")
load_L <- function(f) readRDS(f)$local_data
base <- load_L(file.path(out_dir, "models-stage1.rds"))
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
cov <- "log_pop + young + old + rdi + urban + water"
run <- function(D, rs = "rec_same", rd = "rec_diff", dr = "drought6", fe = "Country^Year", cl = ~Country, extra = "", meta) {
  f <- paste(rs, "+", rd, "+ conc_same + conc_diff +", dr, "+ hazard +", cov, extra, "|", fe)
  out <- list()
  for (k in c("PPML", "OLS")) {
    m <- tryCatch(if (k == "PPML") fepois(as.formula(paste("displacement ~", f)), D, cluster = cl) else
                  feols(as.formula(paste("log(displacement) ~", f)), D, cluster = cl), error = function(e) NULL)
    if (is.null(m)) next
    ct <- coeftable(m); ct <- ct[grepl(paste0("^", rs), rownames(ct)), , drop = FALSE]
    out[[k]] <- data.table(estimand = k, term = sub(paste0("^", rs), "", rownames(ct)), est = ct[, 1], se = ct[, 2], n = nobs(m))
  }
  cbind(rbindlist(out), as.data.table(meta))
}
mod <- function(...) { m <- M; a <- list(...); m[names(a)] <- a; m }
res <- list(run(base, meta = M))
# radius (covariates, exposure and drought at that radius)
for (r in c(50, 200)) { D <- load_L(file.path(out_dir, sprintf("models-stage1-r%d.rds", r))); res[[length(res) + 1]] <- run(D, meta = mod(radius = paste(r, "km"))) }
# windows
for (w in c(90, 730)) { D <- copy(base); D[, `:=`(rs_w = band(get(sprintf("rec_same_%d_100", w))), rd_w = band(get(sprintf("rec_diff_%d_100", w))))]
  res[[length(res) + 1]] <- run(D, rs = "rs_w", rd = "rd_w", meta = mod(window = sprintf("31–%d days", w))) }
# drought scales
res[[length(res) + 1]] <- run(base, dr = "drought3", meta = mod(drought = "SPEI-3"))
res[[length(res) + 1]] <- run(base, dr = "drought12", meta = mod(drought = "SPEI-12"))
# samples
if (file.exists(file.path(without_temperature_dir, "models-stage1.rds"))) res[[length(res) + 1]] <- run(load_L(file.path(without_temperature_dir, "models-stage1.rds")), meta = mod(sample = "Without extreme temperature"))
if (file.exists(file.path(out_dir, "models-stage1-sens-waveaction.rds"))) res[[length(res) + 1]] <- run(load_L(file.path(out_dir, "models-stage1-sens-waveaction.rds")), meta = mod(sample = "With wave action"))
res[[length(res) + 1]] <- run(base[displacement <= quantile(displacement, 0.99)], meta = mod(sample = "Without largest 1%"))
# form, density, FE, clustering
res[[length(res) + 1]] <- run(base, rs = "rec_same_log", rd = "rec_diff_log", meta = mod(form = "log(1 + count)"))
res[[length(res) + 1]] <- run(base, extra = "+ lr_density", meta = mod(density = "Yes"))
res[[length(res) + 1]] <- run(base, fe = "Country + Year", meta = mod(fe = "Country + year"))
res[[length(res) + 1]] <- run(base, cl = ~Country^Year, meta = mod(cluster = "Country-year"))
S <- rbindlist(res, fill = TRUE)
S[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(S, file.path(out_dir, "specification-curve.csv"))
