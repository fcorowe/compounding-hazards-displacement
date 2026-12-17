suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(fixest)
  library(scales)
})
out_dir <- Sys.getenv("OUT_DIR", "build")
source("code/05_figures/fig-style.R")
source("code/04_analyses/figure-data.R")
library(splines)
L <- readRDS(file.path(out_dir, "models-stage1.rds"))$local_data
L[, `:=`(any_same = as.integer(rec_same_365_100 > 0), any_diff = as.integer(rec_diff_365_100 > 0))]
MOD <- c(young = "Population under 15 (%)", old = "Population 65 and over (%)", rdi = "Relative deprivation (GRDI, 0–100)",
         urban = "Urban share (%)", edu_index = "Education index (GDL, 0–1)", hc_logmin = "Travel time to healthcare (minutes)",
         rural = "Rural share (%)")
MAIN <- c("young", "old", "rdi", "urban", "edu_index", "hc_logmin")   # Figure 5; rural share in the SM only
SHORT <- c(young = "Under 15", old = "65 and over", rdi = "GRDI", urban = "Urban", edu_index = "Education", hc_logmin = "Healthcare\ntravel time", rural = "Rural")
base_ctrl <- c("young", "old", "rdi", "urban")
ctrl_for <- function(m) paste("any_diff + conc_same + conc_diff + drought6 + hazard + log_pop +",
                              paste(c(setdiff(base_ctrl, m), "water"), collapse = " + "), "| Country^Year")
EST2 <- c(PPML = "Total displacement (PPML)", OLS = "Typical displacement (OLS)"); ESTC <- setNames(unname(EST), EST2)
fit2 <- function(rhs, D, cl = ~Country) list(
  PPML = fepois(as.formula(paste("displacement ~", rhs)), D, cluster = cl),
  OLS  = feols(as.formula(paste("log(displacement) ~", rhs)), D, cluster = cl))

curves <- list(); rugs <- list(); bins <- list(); lin <- list()
for (m in names(MOD)) {
  D <- L[is.finite(get(m))]; x <- D[[m]]
  q <- quantile(x, c(0.01, 1/3, 2/3, 0.99))
  B <- ns(x, knots = q[2:3], Boundary.knots = q[c(1, 4)])
  for (k in 1:3) { set(D, j = paste0("b", k), value = B[, k]); set(D, j = paste0("pb", k), value = D$any_same * B[, k]) }
  ms <- fit2(paste("any_same + pb1 + pb2 + pb3 + b1 + b2 + b3 +", ctrl_for(m)), D)
  grid <- seq(quantile(x, 0.02), quantile(x, 0.98), length.out = 120)
  Bg <- cbind(1, predict(B, grid))
  for (k in names(ms)) {
    nm <- c("any_same", "pb1", "pb2", "pb3"); b <- coef(ms[[k]])[nm]; V <- vcov(ms[[k]])[nm, nm]
    eta <- drop(Bg %*% b); se <- sqrt(rowSums((Bg %*% V) * Bg))
    curves[[paste(m, k)]] <- data.table(moderator = m, estimand = k, m = grid, irr = exp(eta), lo = exp(eta - 1.96 * se), hi = exp(eta + 1.96 * se))
  }
  rugs[[m]] <- data.table(moderator = m, m = x[x >= min(grid) & x <= max(grid)])
  # (a) within-country bins
  for (nb in 3:5) {
    if ("bin" %in% names(D)) D[, bin := NULL]
    D[, bin := pmin(nb, 1L + findInterval(rank(get(m), ties.method = "average") / (.N + 1), seq_len(nb - 1) / nb)), by = Country]
    D[, bin := factor(bin, levels = seq_len(nb))]
    mb <- fit2(paste("i(bin, any_same) + i(bin, ref = 1) +", sub("\\|", paste("+", m, "|"), ctrl_for(m))), D)
    for (k in names(mb)) { ct <- coeftable(mb[[k]]); ct <- ct[grepl("^bin::\\d+:any_same$", rownames(ct)), , drop = FALSE]
      j <- as.integer(sub("^bin::(\\d+):any_same$", "\\1", rownames(ct)))
      bins[[paste(m, nb, k)]] <- data.table(moderator = m, nbins = nb, estimand = k, pct = 100 * (j - 0.5) / nb, irr = exp(ct[, 1]),
                                            lo = exp(ct[, 1] - 1.96 * ct[, 2]), hi = exp(ct[, 1] + 1.96 * ct[, 2])) }
  }
  # (b) linear per SD; within-country deviation vs country mean
  s <- sd(x); D[, `:=`(z = (get(m) - mean(get(m))) / s, zc = (mean(get(m)) - mean(x)) / s), by = Country]
  D[, `:=`(ztot = (get(m) - mean(x)) / s)]
  ml <- fit2(paste("any_same + any_same:ztot + ztot +", ctrl_for(m)), D)
  mw <- fit2(paste("any_same + any_same:z + any_same:zc + z +", ctrl_for(m)), D)
  for (k in names(ml)) {
    get_t <- function(mod, t, lab) { ct <- coeftable(mod); data.table(moderator = m, estimand = k, term = lab, irr = exp(ct[t, 1]),
                                        lo = exp(ct[t, 1] - 1.96 * ct[t, 2]), hi = exp(ct[t, 1] + 1.96 * ct[t, 2]), p = ct[t, 4]) }
    lin[[paste(m, k)]] <- rbind(get_t(ml[[k]], "any_same:ztot", "Linear (all variation)"),
                                get_t(mw[[k]], "any_same:z", "Within country"), get_t(mw[[k]], "any_same:zc", "Between countries"))
  }
}
C <- rbindlist(curves); RG <- rbindlist(rugs); BN <- rbindlist(bins); LN <- rbindlist(lin)
for (x in list(C, BN, LN)) x[, est_lab := factor(EST2[estimand], levels = EST2)]
for (x in list(C, RG, BN, LN)) x[, mod_lab := factor(MOD[moderator], levels = MOD)]
fwrite(C, file.path(out_dir, "moderation-curves.csv")); fwrite(BN, file.path(out_dir, "moderation-bins.csv")); fwrite(LN, file.path(out_dir, "moderation-linear.csv"))

strips <- RG[, {
  grid <- C[moderator == .BY$moderator, m]
  kd <- density(m, from = min(grid), to = max(grid), n = 200)
  .(x = kd$x, a = 0.75 * kd$y / max(kd$y), width = diff(kd$x[1:2]))
}, by = moderator]
for (f in c("fig5", "figS-moderation-rural")) {
  keep <- if (f == "fig5") MAIN else "rural"
  put(f, "curves", C[moderator %in% keep])
  put(f, "density", strips[moderator %in% keep])
}
put("fig5", "gradients", LN[moderator %in% MAIN & term != "Linear (all variation)"])
put("figS-moderation-bins", "groups", BN)
put("figS-moderation-linear", "gradients", LN)
