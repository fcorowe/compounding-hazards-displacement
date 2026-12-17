# 02_key-estimates.R — key estimates table (PPML, OLS log, national) and headline descriptives from models-stage1.rds; output $OUT_DIR/key-estimates.csv
suppressPackageStartupMessages({library(data.table); library(fixest)})
o <- Sys.getenv("OUT_DIR", "build")
M <- readRDS(file.path(o, "models-stage1.rds")); L <- M$local_data
rhs <- "rec_same + rec_diff + conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water | Country^Year"
mo <- feols(as.formula(paste("log(displacement) ~", rhs)), L, cluster = ~Country)
tb <- function(m, lab) { ct <- coeftable(m); data.table(model = lab, term = rownames(ct), irr = exp(ct[,1]), lo = exp(ct[,1]-1.96*ct[,2]), hi = exp(ct[,1]+1.96*ct[,2]), p = ct[,4]) }
X <- rbind(tb(M$local, "PPML"), tb(mo, "logOLS"), tb(M$national, "Nat-episode"), tb(M$national_records, "Nat-record"))
X <- X[grepl("rec_|conc_|drought", term)]
print(X[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)], nrows = 200)
fwrite(X, file.path(o, "key-estimates.csv"))
evt <- readRDS(file.path(o, "local-events.rds"))[in_core == TRUE]
cat("events", nrow(evt), "any prior same:", round(mean(evt$rec_same_365_100 > 0), 3), " 5+:", round(mean(evt$rec_same_365_100 >= 5), 3),
    " any prior diff:", round(mean(evt$rec_diff_365_100 > 0), 3), " any conc same:", round(mean(evt$conc_same_30_100 > 0), 3), "\n")
cat("L obs", nobs(M$local), " median disp", median(L$displacement), " multi-loc", sum(L$n_locations > 1), "\n")
s <- sort(L$displacement, decreasing = TRUE); cat("top1% share", round(sum(s[1:ceiling(.01*length(s))])/sum(s), 3), "\n")
cat("drought share", round(mean(L$drought6, na.rm=TRUE),3), "\n")
