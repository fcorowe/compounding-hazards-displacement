# The location sensitivity models use the same within-place specification
# as Fig. 3. Check both fixed-effect and regressor first-order conditions.
location_scores <- function(model, data) {
  used <- data[obs(model)]
  y <- used$displacement
  residual <- y - fitted(model)
  stopifnot(length(y) == nobs(model), all(is.finite(residual)))
  groups <- data.table(y = y, residual = residual, country = used$Country,
                       year = used$Year, cell = used$cell)
  by_country_year <- groups[, abs(sum(residual)) / sum(y), by = .(country, year)]$V1
  by_cell <- groups[, abs(sum(residual)) / sum(y), by = cell]$V1
  X <- model.matrix(model, type = "rhs")
  stopifnot(nrow(X) == length(y))
  denom <- colSums(abs(X * y))
  raw <- abs(colSums(X * residual))
  score <- ifelse(denom > 0, raw / denom, ifelse(raw == 0, 0, Inf))
  c(fe = max(by_country_year, by_cell), reg = max(score))
}

location_predictor <- function(base, data) {
  eta <- predict(base, newdata = data, type = "link")
  missing <- !is.finite(eta)
  if (any(missing)) {
    # For groups absent from the reference fit, initialise their contribution
    # at zero and retain all other available components of the predictor.
    rhs <- delete.response(terms(formula(base, type = "linear")))
    frame <- model.frame(rhs, data, na.action = na.pass)
    X <- model.matrix(rhs, frame)
    stopifnot(nrow(X) == nrow(data))
    b <- coef(base)
    value <- as.vector(X[, names(b), drop = FALSE] %*% b)
    effects <- fixef(base)
    for (name in names(effects)) {
      key <- if (name == "Country^Year") paste(data$Country, data$Year, sep = "_") else as.character(data[[name]])
      contribution <- effects[[name]][key]
      contribution[is.na(contribution)] <- 0
      value <- value + contribution
    }
    eta[missing] <- value[missing]
  }
  eta
}

# Keep each analysis's reference fit in memory. The two designated refits
# always start from their matching baseline, even if solver defaults change.
location_ppml <- function(reference, target, diagnostic_file) {
  base <- limits <- NULL
  function(fo, data, spec, variant) {
    refit <- spec == "B1" && variant == target
    initial <- withCallingHandlers(
      fepois(fo, data, cluster = ~Country, glm.iter = 200),
      warning = function(w) {
        if (refit && startsWith(conditionMessage(w), "Absence of convergence:")) {
          message(variant, " B1 initial fit reached its iteration limit. Applying the planned warm start.")
          invokeRestart("muffleWarning")
        }
      })
    if (!refit) {
      if (!isTRUE(initial$convStatus)) stop("PPML did not converge for ", variant, " ", spec)
      if (spec == "B1" && variant == reference) {
        base <<- initial
        limits <<- 10 * location_scores(base, data)
        stopifnot(all(is.finite(limits)))
      }
      return(initial)
    }
    stopifnot(!is.null(base), isTRUE(base$convStatus))
    rows <- obs(initial)
    eta <- location_predictor(base, data)[rows]
    stopifnot(length(eta) == nobs(initial), all(is.finite(eta)))
    fit <- fepois(fo, data, cluster = ~Country, glm.iter = 1000, etastart = eta)
    stopifnot(identical(obs(fit), rows), nobs(fit) == nobs(initial),
              identical(names(coef(fit)), names(coef(initial))))
    scores <- location_scores(fit, data)
    accepted <- isTRUE(fit$convStatus) && all(is.finite(scores)) && all(scores <= limits)
    fwrite(data.table(variant = variant, reference = reference, spec = spec, estimand = "PPML",
                      n = nobs(fit), iterations = fit$iterations, converged = isTRUE(fit$convStatus),
                      fe_max = scores[["fe"]], fe_limit = limits[["fe"]],
                      regressor_max = scores[["reg"]], regressor_limit = limits[["reg"]],
                      accepted = accepted), diagnostic_file)
    if (!accepted) stop("Warm-start PPML failed the convergence checks for ", variant)
    fit
  }
}
