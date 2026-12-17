# Same preparation, country-year FE, controls and country clustering as 160.
source("code/04_analyses/21_place-checks.R")
dest <- file.path(Sys.getenv("OUT_DIR"), "coauthor/task-e")
dir.create(dest, recursive=TRUE, showWarnings=FALSE)
writeLines(character(),file.path(dest,"diagnostics.csv"))
L[, any_prior := as.integer(any_same == 1 | any_diff == 1)]
stopifnot(all(L$any_prior == (L$rec_same_365_100 + L$rec_diff_365_100 > 0)))
ref <- reference("country_year")
counts <- L[obs(ref$fit), .(retained=.N, exposed=sum(any_prior), neither=sum(!any_prior),
                            both=sum(any_same & any_diff)), by=hz]
stopifnot(all(counts$exposed > 0 & counts$neither > 0))
fwrite(counts, file.path(dest,"support.csv"))
res <- rbindlist(lapply(c("PPML","OLS"),function(est)
  checked_fit("hazard", "i(hz, any_prior)", "country_year", est, ref, dest)))
stopifnot(nrow(res)==10, all(res$n==13063))
fwrite(res,file.path(dest,"checked-estimates.csv"))
