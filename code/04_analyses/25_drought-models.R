# Change only the drought regressor in 16/16b. Keep original NA and FE removal.
suppressPackageStartupMessages({library(data.table);library(fixest)})
setFixest_nthreads(1)
setDTthreads(1)
dest <- file.path(Sys.getenv("OUT_DIR"), "coauthor/task-d")
M <- readRDS(file.path(Sys.getenv("OUT_DIR"), "models-stage1.rds"))
L <- M$local_data
ids <- obs(M$local)
X <- fread(file.path(dest,"windows.csv"))
stopifnot(length(ids)==13063,all(L$event_ID[ids]==X$event_ID),!anyDuplicated(X$event_ID),
          max(abs(L$spei6[ids]-X$main))<1e-12,all(is.finite(X$mean6)),all(is.finite(X$mean12)))
# Unused rows retain their original drought term and all original reasons for exclusion.
# For all retained rows replace only drought6. Verify identical ordered rows on every fit.
original <- L$drought6
stats <- rbindlist(lapply(c("main","mean12","mean6"),function(name){
  z <- X[[name]]
  data.table(window=name,n=length(z),drought=sum(z<=-1),share=mean(z<=-1),
             corr_continuous=cor(z,X$main),corr_binary=cor(z<=-1,X$main<=-1),
             corr_indicator_vs_main_index=cor(z<=-1,X$main),corr_index_vs_main_indicator=cor(z,X$main<=-1),
             entered=sum(z<=-1 & X$main> -1),left=sum(z> -1 & X$main<=-1))
}))
fwrite(stats,file.path(dest,"prevalence.csv"))
# Use the same convergence criteria as the place fixed-effect models.
for (e in parse("code/04_analyses/21_place-checks.R"))
  if (is.call(e) && identical(e[[1]],as.name("<-")) && identical(e[[2]],as.name("scores"))) eval(e)
stopifnot(is.function(scores))
pp <- formula(M$local)
ols <- pp
ols[[2L]] <- quote(log(displacement))
print(pp);print(ols)
stopifnot(identical(all.vars(pp)[-1],all.vars(ols)[-1]))
main <- fepois(pp,L,cluster=~Country)
stopifnot(isTRUE(main$convStatus),identical(obs(main),ids))
limits <- scores(main)
fits <- list()
diagnostics <- list()
for (spec in c("main","mean12_index","mean12_flag","mean6_index","mean6_flag")) {
  term <- X[[sub("_.*","",spec)]]
  if (!endsWith(spec,"_index")) term <- as.integer(term<=-1)
  L[,drought6:=as.numeric(original)]
  set(L,i=ids,j="drought6",value=as.numeric(term))
  stopifnot(all(L$drought6[ids]==term))
  for (est in c("PPML","logOLS")) {
    pois <- est=="PPML"
    m <- if (!pois) feols(ols,L,cluster=~Country) else if (spec=="main") main else fepois(pp,L,cluster=~Country)
    for (attempt in c("default","warm")) {
      if (attempt=="warm") {
        stopifnot(spec!="main",pois)
        m <- fepois(pp,L,cluster=~Country,glm.iter=1000,etastart=main$linear.predictors)
      }
      stopifnot(identical(obs(m),ids),is.null(m$collin.var),nobs(m)==13063L,
                identical(names(coef(m)),names(coef(main))))
      s <- if (pois) scores(m) else data.table(fe_max=NA_real_,fe_p99=NA_real_,
                                               reg_max=NA_real_,worst_term=NA_character_)
      s[, `:=`(model=spec,estimator=est,n=nobs(m),start=attempt,
          iterations=if(pois)m$iterations else NA_integer_,solver=if(pois)isTRUE(m$convStatus) else NA,
          fe_limit=if(pois)10*limits$fe_max else NA_real_,reg_limit=if(pois)10*limits$reg_max else NA_real_)]
      s[, foc:=fe_max<=fe_limit & reg_max<=reg_limit]
      ok <- !pois || isTRUE(s$solver & s$foc)
      s[, accepted:=ok]
      diagnostics[[length(diagnostics)+1L]] <- s
      if(ok) break
    }
    terms <- c("drought6","rec_same1","rec_same2-4","rec_same5+")
    ct <- coeftable(m)[terms,,drop=FALSE]
    fit <- data.table(model=spec,estimator=est,n=nobs(m),term=terms,accepted=ok,
                      beta=ct[,1],se=ct[,2])
    if(!ok) fit[, `:=`(beta=NA_real_,se=NA_real_)]
    fit[, `:=`(ratio=exp(beta),lo=exp(beta-1.96*se),hi=exp(beta+1.96*se))]
    fits[[length(fits)+1L]] <- fit
  }
}
ans <- rbindlist(fits)
fwrite(rbindlist(diagnostics),file.path(dest,"diagnostics.csv"))
stopifnot(nrow(ans)==40)
ans[term=="drought6",term:="drought"]
fwrite(ans,file.path(dest,"estimates.csv"))
print(stats);print(rbindlist(diagnostics));print(sessionInfo())
