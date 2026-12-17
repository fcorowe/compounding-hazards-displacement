# Run from the repository root after 160, with the same OUT and RES.
# Reuse 160's exact preparation, formula builder and default cold fits.
stopifnot(Sys.getenv("RES") == file.path(Sys.getenv("OUT_DIR"), "coauthor/task-c"))
for (expr in parse("code/04_analyses/20_heterogeneity-place.R")) {
  if (identical(expr, quote(res <- list()))) break
  eval(expr)
}
setFixest_nthreads(1)
setDTthreads(1)
stopifnot(nrow(L) == 13486, !anyDuplicated(L$event_ID), all(L$displacement > 0),
          setequal(L$Year, 2008:2023),
          !anyNA(L[, .(lat, lon, region, hz, any_same, any_diff)]))
# Pooled prior-only references on each target's FE structure (16 and 26 B0).
# The same 10x limits apply to the default and the one permitted warm fit.
scores <- function(mod) {
  used <- L[obs(mod)]
  y <- used$displacement
  mu <- fitted(mod)
  X <- model.matrix(mod, type = "rhs", data = used)
  stopifnot(nrow(X) == length(y), identical(colnames(X), names(coef(mod))),
            max(abs(drop(X %*% coef(mod)) + mod$sumFE - mod$linear.predictors)) < 1e-8,
            max(abs((y - mu) - residuals(mod, type = "response"))) < 1e-8)
  err <- y - mu
  families <- list(country_year = paste(used$Country, used$Year))
  if ("cell" %in% mod$fixef_vars) families$cell <- used$cell
  fe <- unlist(lapply(families, function(k) {
    data.table(k, err, y)[, abs(sum(err)) / sum(y), by = k]$V1
  }))
  num <- abs(colSums(X * err))
  den <- colSums(abs(X * y))
  reg <- ifelse(den > 0, num / den, ifelse(num == 0, 0, Inf))
  data.table(fe_max = max(fe), fe_p99 = as.numeric(quantile(fe, .99)),
             reg_max = max(reg), worst_term = names(reg)[which.max(reg)])
}

reference <- function(fk) {
  f <- as.formula(paste("displacement ~ rec_same + rec_diff +", ctrl, "|", fes[[fk]]))
  ref <- if (fk == "country_year_cell") {
    L[, `:=`(ps = rec_same, pd = rec_diff)]
    readRDS(file.path(Sys.getenv("OUT_DIR"), "convergence/models/main-B0.rds"))
  } else fepois(f, L, cluster = ~Country, glm.iter = 200)
  stopifnot(isTRUE(ref$convStatus))
  sc <- scores(ref)
  if (fk == "country_year_cell") {
    old <- fread(file.path(Sys.getenv("OUT_DIR"), "convergence/main-foc.csv"))[task_id == "main-B0"]
    stopifnot(abs(sc$fe_max - old$fe_max) < 1e-10,
              abs(sc$reg_max - old$regressor_max) < 1e-10)
  } else {
    old <- readRDS(file.path(out_dir, "models-stage1.rds"))$local
    stopifnot(max(abs(coef(ref) - coef(old))) < 1e-8)
  }
  list(fit = ref, scores = sc)
}

checked_fit <- function(label, rhs, fk, est, ref, dest, baseline = NULL) {
  mod <- fit1(rhs, fes[[fk]], est)
  used <- obs(mod)
  stopifnot(identical(used, obs(ref$fit)), is.null(mod$collin.var))
  if (!is.null(baseline)) {
    target <- est
    cold <- baseline[model == label & fe == fk & estimand == target]
    stopifnot(nrow(cold) > 0, all(is.finite(coef(mod)[cold$term])),
              max(abs(coef(mod)[cold$term] - cold$est)) < 1e-7,
              max(abs(se(mod)[cold$term] - cold$se)) < 1e-7)
  }
  for (attempt in c("default", "warm")) {
    if (attempt == "warm") {
      # Both the coefficients and all fixed effects enter the start on identical rows.
      eta <- ref$fit$linear.predictors
      stopifnot(length(eta) == length(used), all(is.finite(eta)))
      f <- as.formula(paste("displacement ~", rhs, "+", ctrl, "|", fes[[fk]]))
      mod <- fepois(f, L, cluster = ~Country, etastart = eta, glm.iter = 1000)
      stopifnot(identical(obs(mod), used), is.null(mod$collin.var))
    }
    pp <- est == "PPML"
    conv <- !pp || isTRUE(mod$convStatus)
    sc <- if (pp) scores(mod) else data.table(fe_max=NA_real_, fe_p99=NA_real_,
                                              reg_max=NA_real_, worst_term=NA_character_)
    sc[, `:=`(model=label, fe=fk, estimand=est, attempt=attempt, n=length(used),
              cells=if (fk=="country_year_cell") uniqueN(L$cell[used]) else NA_integer_,
              iterations=if (pp) mod$iterations else NA_integer_, converged=conv,
              fe_limit=if (pp) 10*ref$scores$fe_max else NA_real_,
              reg_limit=if (pp) 10*ref$scores$reg_max else NA_real_)]
    sc[, foc_pass := fe_max <= fe_limit & reg_max <= reg_limit]
    ok <- conv && (!pp || isTRUE(sc$foc_pass))
    sc[, accepted := ok]
    print(sc)
    flush.console()
    log <- file.path(dest, "diagnostics.csv")
    fwrite(sc, log, append = isTRUE(file.size(log) > 0))
    if (ok) break
  }
  ct <- coeftable(mod)
  terms <- grep("^(hz|region)::", rownames(ct), value=TRUE)
  out <- data.table(model=label, fe=fk, estimand=est, term=terms,
                    group=sub(".*::(.*):.*", "\\1", terms),
                    type=sub(".*:any_", "", terms), n=length(used), accepted=ok,
                    beta=ct[terms,1], se=ct[terms,2])
  out[, group_n := vapply(group, function(g) sum(if (label=="region")
    L$region[used]==g else L$hz[used]==g), integer(1))]
  if (!ok) out[, `:=`(beta=NA_real_, se=NA_real_)]
  out[, `:=`(ratio=exp(beta), lo=exp(beta-1.96*se), hi=exp(beta+1.96*se))]
  out
}

if (sys.nframe() == 0L) {
  raw <- fread(file.path(res_dir,"heterogeneity-place-estimates.csv"))
  writeLines(character(),file.path(res_dir,"diagnostics.csv"))
  fits <- list()
  for (fk in names(fes)) {
    ref <- reference(fk)
    for (label in c("hazard","region")) for (est in c("OLS","PPML")) {
      rhs <- if (label=="hazard") "i(hz, any_same) + i(hz, any_diff)" else
        "i(region, any_same) + i(region, any_diff)"
      fits[[length(fits)+1]] <- checked_fit(label, rhs, fk, est, ref, res_dir, raw)
    }
  }
  results <- rbindlist(fits)
  stopifnot(nrow(results)==88)
  fwrite(results,file.path(res_dir,"checked-estimates.csv"))
}
