# PPML with a cold start and one warm refit for each non-converged specification.
suppressPackageStartupMessages({library(data.table); library(fixest)})
args <- commandArgs(TRUE)
root <- normalizePath(args[1]); mode <- args[2]
dest <- file.path(Sys.getenv("OUT_DIR"), "convergence")
input <- Sys.getenv("OUT_DIR")
setFixest_nthreads(1)
# Reuse the original preparation and specification definitions verbatim, without
# executing its PART blocks or writing to its OUT/FIG folders.
src <- parse(file.path(root, "code/04_analyses/07_compounding-checks.R"))
out_dir <- input
for (expr in src) {
  text <- paste(deparse(expr), collapse=" ")
  if (startsWith(text, "if (PART ==")) break
  if (startsWith(text, "suppressPackageStartupMessages") ||
      startsWith(text, "out_dir <-") || startsWith(text, "source(")) next
  eval(expr)
}
L <- prep("models-stage1.rds")
task_data <- function(t) {
  D <- switch(t$dataset, r50=prep("models-stage1-r50.rds",50),
              r200=prep("models-stage1-r200.rds",200),
              w730=prep("models-stage1.rds",w=730), copy(L))
  if (t$kind == "country") D <- D[Country != t$omitted]
  if (t$kind == "region") D <- D[World.Region != t$omitted]
  if (t$kind == "event") D <- D[event_ID != as.numeric(t$omitted)]
  if (t$variant == "Without largest event") D <- D[displacement < max(displacement)]
  if (t$variant == "Without largest 1%") D <- D[displacement <= quantile(displacement,.99)]
  if (SPECS[[t$spec]]$comp) D <- D[complete == TRUE]
  D
}
formula_for <- function(t) as.formula(paste("displacement ~", SPECS[[t$spec]]$rhs,
  "+",ctl,"|",sub("CELL",t$cellvar,SPECS[[t$spec]]$fe)))
fit_one <- function(t, warm=FALSE) {
  D <- task_data(t); fo <- formula_for(t)
  warnings <- character(); start_info <- list()
  extra <- list()
  if (warm) {
    base <- readRDS(file.path(dest,"models",paste0("main-",t$spec,".rds")))
    stopifnot(isTRUE(base$convStatus))
    # etastart transports BOTH beta and the estimated FE contributions. Using
    # start=beta alone would reinitialize FE and would not implement the rule.
    eta <- predict(base, newdata=D, type="link")
    missing <- !is.finite(eta)
    # These are levels removed from the reference estimation (NA/singletons).
    # They get zero for unavailable FE contributions; the first IRLS step
    # estimates the target model's FE, including alternative grid variants.
    if (any(missing)) {
      rhs <- as.formula(paste("~",SPECS[[t$spec]]$rhs,"+",ctl))
      frame <- model.frame(rhs,D,na.action=na.pass)
      X <- model.matrix(rhs,frame)
      stopifnot(nrow(X)==nrow(D))
      b <- coef(base); val <- as.vector(X[,names(b),drop=FALSE] %*% b)
      ff <- fixef(base)
      for (nm in names(ff)) {
        key <- if (nm == "Country^Year") paste(D$Country,D$Year,sep="_") else as.character(D[[nm]])
        add <- ff[[nm]][key]; add[is.na(add)] <- 0
        val <- val + add
      }
      eta[missing] <- val[missing]
      # Rows excluded for missing covariates will also be excluded by fixest.
      eta[!is.finite(eta)] <- 0
    }
    cold <- readRDS(file.path(dest,"models",paste0(t$task_id,"-cold.rds")))
    selection <- obs(cold)
    # fixest 0.13.2 validates etastart AFTER NA/perfect-FE removal. Supply
    # the same ordered estimation rows recorded by the unchanged cold fit;
    # the data passed to fepois, FE removal and all settings stay unchanged.
    extra$etastart <- eta[selection]
    stopifnot(length(extra$etastart)==nobs(cold),all(is.finite(extra$etastart)))
    start_info <- list(reference=paste0("main-",t$spec), unavailable_eta=sum(missing),
                       estimation_eta_fallback=sum(missing[selection]),
                       starting_eta_min=min(eta), starting_eta_max=max(eta))
  }
  started <- Sys.time()
  m <- withCallingHandlers(do.call(fepois,c(list(fml=fo,data=D,cluster=~Country,
                        glm.iter=if(warm)1000 else 200),extra)),
             warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
  if(warm)stopifnot(identical(obs(m),selection),nobs(m)==nobs(cold))
  row <- data.table(task_id=t$task_id,kind=t$kind,variant=t$variant,omitted=t$omitted,
    spec=t$spec,cellvar=t$cellvar,dataset=t$dataset,warm=warm,
    converged=isTRUE(m$convStatus),iterations=m$iterations,deviance=m$deviance,n=nobs(m),
    seconds=as.numeric(difftime(Sys.time(),started,units="secs")),
    warnings=paste(warnings,collapse=" | "),
    unavailable_eta=if(warm) start_info$unavailable_eta else NA_integer_,
    estimation_eta_fallback=if(warm) start_info$estimation_eta_fallback else NA_integer_)
  ct <- coeftable(m); keep <- grepl("^(ps|fs)",rownames(ct))
  estimates <- data.table(task_id=t$task_id,term=rownames(ct)[keep],
       est=ct[keep,1],se=ct[keep,2],p=ct[keep,4],n=nobs(m))
  estimates[,`:=`(ratio=exp(est),lo=exp(est-1.96*se),hi=exp(est+1.96*se))]
  list(model=m,data=D,metadata=row,estimates=estimates,start_info=start_info)
}
foc <- function(m,D,t) {
  used <- obs(m); D <- D[used]; y <- D$displacement; mu <- fitted(m)
  stopifnot(length(y)==length(mu),all(is.finite(mu)))
  residual <- y-mu
  keys <- list(country_year=paste(D$Country,D$Year,sep="_"))
  if (t$spec != "A1") keys$place <- as.character(D[[t$cellvar]])
  groups <- rbindlist(lapply(names(keys),function(k){
    z <- data.table(group=keys[[k]],residual=residual,y=y)
    a <- z[,.(score=sum(residual),denominator=sum(y)),by=group]
    a[,`:=`(type=k,normalised=abs(score)/denominator)];a
  }))
  X <- model.matrix(m,type="rhs")
  stopifnot(nrow(X)==length(y))
  denom <- colSums(abs(X*y)); raw <- abs(colSums(X*residual))
  score <- ifelse(denom>0,raw/denom,ifelse(raw==0,0,Inf))
  reg <- data.table(term=colnames(X),score=raw,denominator=denom,normalised=score)
  summary <- data.table(task_id=t$task_id,fe_max=max(groups$normalised),
    fe_p99=unname(quantile(groups$normalised,.99)),regressor_max=max(score),
    groups=nrow(groups),regressors=nrow(reg))
  list(summary=summary,groups=groups,regressors=reg)
}
tasks <- fread(file.path(dest,"tasks.csv"),colClasses=c(task_id="character",omitted="character"))
if (mode == "main") {
  writeLines(capture.output(sessionInfo()),file.path(dest,"session-info.txt"))
  settings <- list(R=as.character(getRversion()),fixest=as.character(packageVersion("fixest")),
    data.table=as.character(packageVersion("data.table")),nthreads=getFixest_nthreads(),
    fixef.tol=formals(fepois)$fixef.tol,glm.tol=formals(fepois)$glm.tol,
    fixef.iter=formals(fepois)$fixef.iter,collin.tol=formals(fepois)$collin.tol)
  fwrite(data.table(setting=names(settings),value=unlist(settings)),file.path(dest,"software-settings.csv"))
  ans <- list(); scores <- list(); transport <- list()
  for(s in names(SPECS)) {
    t <- tasks[task_id==paste0("main-",s)]
    a <- fit_one(t)
    saveRDS(a$model,file.path(dest,"models",paste0("main-",s,".rds")))
    ans[[s]] <- a$metadata; fwrite(a$estimates,file.path(dest,paste0("main-",s,"-estimates.csv")))
    if(isTRUE(a$model$convStatus)) {
      eta <- predict(a$model,newdata=a$data,type="link")
      error <- max(abs(eta[obs(a$model)]-a$model$linear.predictors))
      stopifnot(error<1e-10)
      transport[[s]] <- data.table(spec=s,input_rows=nrow(a$data),
        removed_reference_starts=sum(!is.finite(eta)),estimated_rows=nobs(a$model),
        max_predictor_reconstruction_error=error,pass=TRUE)
      fwrite(rbindlist(transport),file.path(dest,"start-transport-check.csv"))
      z <- foc(a$model,a$data,t);scores[[s]] <- z$summary
      fwrite(z$groups,file.path(dest,paste0("main-",s,"-fe-scores.csv")))
      fwrite(z$regressors,file.path(dest,paste0("main-",s,"-regressor-scores.csv")))
    }
    fwrite(rbindlist(ans),file.path(dest,"main-fits.csv"))
    fwrite(rbindlist(scores),file.path(dest,"main-foc.csv"))
  }
} else if(mode == "inventory") {
  shard <- as.integer(args[3]); tasks <- tasks[kind!="main"]
  tasks <- tasks[(seq_len(.N)-1L) %% 4L == shard]
  target <- file.path(dest,sprintf("inventory-%d.csv",shard))
  done <- if(file.exists(target)) fread(target)$task_id else character()
  for(id in setdiff(tasks$task_id,done)) {
    t <- tasks[task_id==id];cat("START",id,t$variant,t$spec,format(Sys.time(),tz="UTC"),"\n")
    a <- fit_one(t)
    fwrite(a$metadata,target,append=file.exists(target))
    fwrite(a$estimates,file.path(dest,sprintf("cold-estimates-%d.csv",shard)),
           append=file.exists(file.path(dest,sprintf("cold-estimates-%d.csv",shard))))
    if(!isTRUE(a$model$convStatus))saveRDS(a$model,file.path(dest,"models",paste0(id,"-cold.rds")))
    cat("DONE",id,a$model$convStatus,a$model$iterations,"\n");flush.console()
  }
} else if(mode == "warm") {
  flagged <- fread(file.path(dest,"flagged-fits.csv"))$task_id
  for(id in flagged) {
    t <- tasks[task_id==id];cat("WARM",id,t$variant,t$spec,"\n");a <- fit_one(t,TRUE)
    saveRDS(a$model,file.path(dest,"models",paste0(id,"-warm.rds")))
    fwrite(a$metadata,file.path(dest,"warm-fits.csv"),append=file.exists(file.path(dest,"warm-fits.csv")))
    fwrite(a$estimates,file.path(dest,"warm-estimates.csv"),append=file.exists(file.path(dest,"warm-estimates.csv")))
    if(isTRUE(a$model$convStatus)) {
      z <- foc(a$model,a$data,t)
      fwrite(z$summary,file.path(dest,"warm-foc.csv"),append=file.exists(file.path(dest,"warm-foc.csv")))
      fwrite(z$groups,file.path(dest,paste0(id,"-fe-scores.csv")))
      fwrite(z$regressors,file.path(dest,paste0(id,"-regressor-scores.csv")))
    }
  }
} else stop("Unknown mode")
