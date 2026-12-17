# 01_models.R
# Stage 1 core models: Poisson pseudo-maximum likelihood, conditional on a recorded
# displacement event. Local model at event level with country-by-year fixed effects; national model
# with country and year fixed effects. Errors clustered by country.
#
# Inputs : $OUT_DIR/local-events.rds, national-sample.rds, antecedent-drought-events.rds,
#          antecedent-drought-national.rds (scripts 12, 15); geodesic covariates (scripts 13, 14);
#          country-level indicators (World Bank / UNDP; country_level_indicators.csv)
# Output : $OUT_DIR/models-stage1.rds and coefficient tables (CSV); prints model summaries
# Run    : DATA_DIR=... OUT_DIR=... [SINGLE_ONLY=1] Rscript code/03_models/01_models.R

suppressPackageStartupMessages({ library(data.table); library(fixest) })
popmove <- Sys.getenv("DATA_DIR", "restricted")
out_dir <- Sys.getenv("OUT_DIR", "build")
R0 <- as.integer(Sys.getenv("RADIUS", 100))           # primary radius
single_only <- Sys.getenv("SINGLE_ONLY", "0") == "1"   # pipeline test before union covariates exist

# SENS_HAZ (e.g. "Cold wave"): sensitivity sample adding sensitivity-only hazards as outcome events. Their records
# do not count in other events' exposure histories (script 12 neighbour set is core only); outputs get a suffix.
sens_haz <- strsplit(Sys.getenv("SENS_HAZ", ""), ",")[[1]]
evt <- readRDS(file.path(out_dir, "local-events.rds"))[in_core == TRUE | hazard %in% sens_haz]
dr  <- readRDS(file.path(out_dir, "antecedent-drought-events.rds"))
geo <- fread(file.path(popmove, "outputs/events-buffers-geodesic/events-buffers-geodesic.csv.gz"))

# ---- covariates at the event's epoch and the primary radius ------------------------------------
pick <- function(tab, epoch, stem) {               # value of stem_{epoch}_{R0} for each row
  out <- rep(NA_real_, nrow(tab))
  for (y in c(2010L, 2015L, 2020L)) { i <- which(epoch == y); v <- sprintf("%s_%d_%d", stem, y, R0)
    if (length(i) && v %in% names(tab)) out[i] <- tab[[v]][i] }
  out
}
covars <- function(tab, epoch) data.table(
  pop      = pick(tab, epoch, "pop"),
  young    = pick(tab, epoch, "per_young"),
  old      = pick(tab, epoch, "per_old"),
  urban    = pick(tab, epoch, "urban_centre") + pick(tab, epoch, "urban_dense") + pick(tab, epoch, "urban_semi_dense"),
  rural    = pick(tab, epoch, "rural_cluster") + pick(tab, epoch, "rural_low") + pick(tab, epoch, "rural_vlow"),   # SM moderator only
  water    = pick(tab, epoch, "water"),
  rdi      = tab[[sprintf("rdi_%d", R0)]])

single <- evt[n_locations == 1]
cs <- cbind(single[, .(event_ID)], covars(geo[match(single$fid_single, geo$fid)], single$epoch))
cov <- cs
uf <- file.path(popmove, "outputs/events-union-buffers/events-union-buffers.csv.gz")
if (!single_only) {
  if (!file.exists(uf)) stop("union covariates missing: run 02_event-union-buffers.py")
  un <- fread(uf); multi <- evt[n_locations > 1]
  cm <- cbind(multi[, .(event_ID)], covars(un[match(multi$event_ID, un$event_ID)], multi$epoch))
  # age shares for multi-location events: ratio estimate sum(young)/sum(pop) over record-level buffers
  smp <- readRDS(file.path(out_dir, "analysis-sample.rds"))[!(geocode_error), .(fid, event_ID)]
  gg <- merge(smp[event_ID %in% multi$event_ID], geo, by = c("fid", "event_ID"))
  gg[, epoch := multi$epoch[match(event_ID, multi$event_ID)]]
  ag <- gg[, {
    y <- epoch[1]
    .(young = 100 * sum(get(sprintf("pop_young_%d_%d", y, R0))) / sum(get(sprintf("pop_%d_%d", y, R0))),
      old   = 100 * sum(get(sprintf("pop_old_%d_%d", y, R0))) / sum(get(sprintf("pop_%d_%d", y, R0))))
  }, by = event_ID]
  cm[ag, on = "event_ID", `:=`(young = i.young, old = i.old)]
  cov <- rbind(cs, cm)
}
# ---- covariates recomputed after re-geocoding, and healthcare access (script 17) ----
cf <- file.path(out_dir, "cloud-covariates.csv")
if (file.exists(cf) && !single_only) {
  cc <- fread(cf)
  cc[, `:=`(urban = get(sprintf("urban_centre_%d", R0)) + get(sprintf("urban_dense_%d", R0)) + get(sprintf("urban_semi_dense_%d", R0)),
            rural = get(sprintf("rural_cluster_%d", R0)) + get(sprintf("rural_low_%d", R0)) + get(sprintf("rural_vlow_%d", R0)))]
  key_of <- function(e) ifelse(e$n_locations == 1, paste0("r", e$fid_single), paste0("e", e$event_ID))
  evt[, unit_id := key_of(evt)]
  upd <- cc[!is.na(get(sprintf("pop_%d", R0))), .(unit_id, pop = get(sprintf("pop_%d", R0)), young = get(sprintf("per_young_%d", R0)),
            old = get(sprintf("per_old_%d", R0)), urban, rural, water = get(sprintf("water_%d", R0)), rdi = get(sprintf("rdi_%d", R0)))]
  upd <- merge(evt[, .(event_ID, unit_id)], upd, by = "unit_id")[, unit_id := NULL]
  cov <- rbind(cov[!(event_ID %in% upd$event_ID)], upd, fill = TRUE)
  hc <- merge(evt[, .(event_ID, unit_id)], cc[, .(unit_id, hc_logmin = get(sprintf("hc_logmin_%d", R0)),
                                                hc_share60 = get(sprintf("hc_share60_%d", R0)))], by = "unit_id")[, unit_id := NULL]
  cov <- merge(cov, hc, by = "event_ID", all.x = TRUE)
  cat("covariates replaced from re-geocoded units:", nrow(upd), "events; healthcare attached:", sum(!is.na(cov$hc_logmin)), "\n")
}
# ---- education: population-weighted GDL subnational education index, year before the event ---------
ew <- file.path(out_dir, "education-weights.csv")
if (file.exists(ew) && !single_only) {
  w  <- fread(ew)[radius == R0]
  gi <- fread(file.path(out_dir, "gdl-index.csv"))[, .(idx, gdlcode)]
  ep <- fread(file.path(out_dir, "gdl-education-panel.csv"))[, .(gdlcode, year, edindex, msch)]
  w  <- merge(w, gi, by = "idx", all.x = TRUE)                       # idx 0 = outside any GDL polygon
  ue <- merge(evt[, .(event_ID, unit_id, year = Year - 1L)], w, by = "unit_id", allow.cartesian = TRUE)
  ue <- merge(ue, ep, by = c("gdlcode", "year"), all.x = TRUE)
  ed <- ue[, .(edu_index = sum(pop * edindex, na.rm = TRUE) / sum(pop[!is.na(edindex)]),
               edu_msch  = sum(pop * msch, na.rm = TRUE) / sum(pop[!is.na(msch)]),
               edu_cov   = 100 * sum(pop[!is.na(edindex)]) / sum(pop)), by = event_ID]
  ed[!is.finite(edu_index), edu_index := NA_real_][!is.finite(edu_msch), edu_msch := NA_real_]
  cov <- merge(cov, ed, by = "event_ID", all.x = TRUE)
  cat("education attached:", sum(!is.na(cov$edu_index)), "events; median population coverage",
      round(median(cov$edu_cov, na.rm = TRUE), 1), "%\n")
}
L <- merge(evt, cov, by = "event_ID")
L <- merge(L, dr[, .(event_ID, drought6 = get(sprintf("spei06_%d_drought", R0)), spei6 = get(sprintf("spei06_%d", R0)),
                     drought3 = get(sprintf("spei03_%d_drought", R0)), drought12 = get(sprintf("spei12_%d_drought", R0)))],
           by = "event_ID", all.x = TRUE)
L <- L[is.finite(pop) & pop > 0]                  # drops offshore/zero-population locations
L[, `:=`(log_pop = log(pop), hazard = relevel(factor(hazard), ref = "Flood"),
         rec_same = get(sprintf("rec_same_365_%d_band", R0)), rec_diff = get(sprintf("rec_diff_365_%d_band", R0)),
         conc_same = get(sprintf("conc_same_30_%d_band", R0)), conc_diff = get(sprintf("conc_diff_30_%d_band", R0)))]

f_local <- displacement ~ rec_same + rec_diff + conc_same + conc_diff + drought6 + hazard +
  log_pop + young + old + rdi + urban + water | Country^Year
m_local <- fepois(f_local, data = L, cluster = ~Country)
# Robustness (proposed, not confirmed): long-run record density control; log(1 + count) form
L[, lr_density := log1p(get(sprintf("lr_density_%d", R0)))]
m_local_lr <- fepois(displacement ~ rec_same + rec_diff + conc_same + conc_diff + drought6 + hazard +
  log_pop + young + old + rdi + urban + water + lr_density | Country^Year, data = L, cluster = ~Country)
L[, `:=`(rec_same_log = log1p(get(sprintf("rec_same_365_%d", R0))), rec_diff_log = log1p(get(sprintf("rec_diff_365_%d", R0))),
         conc_same_log = log1p(get(sprintf("conc_same_30_%d", R0))), conc_diff_log = log1p(get(sprintf("conc_diff_30_%d", R0))))]
m_local_log <- fepois(displacement ~ rec_same_log + rec_diff_log + conc_same_log + conc_diff_log + drought6 + hazard +
                        log_pop + young + old + rdi + urban + water | Country^Year, data = L, cluster = ~Country)

# ---- national model --------------------------------------------------------------------------
nat <- readRDS(file.path(out_dir, "national-sample.rds"))
drn <- readRDS(file.path(out_dir, "antecedent-drought-national.rds"))
ci  <- fread(file.path(popmove, "outputs/internal-displacements/country_level_indicators.csv"))
N <- merge(nat, drn[, .(event_ID, iso3, drought6_share = spei06_nat_share_drought, spei6_nat = spei06_nat)], by = "event_ID")
N <- merge(N, ci[, .(iso3 = iso3c, Year = date, gdp_pc = gdp_per_cap_ppp_con_2017, gov_eff = gov_effect_perc_rank)],
           by = c("iso3", "Year"), all.x = TRUE)
band <- function(x) factor(cut(x, c(-1, 0, 1, 4, Inf), labels = c("0", "1", "2-4", "5+")), levels = c("0", "1", "2-4", "5+"))
N[, `:=`(rec_same = band(nat_rec_same_365), rec_diff = band(nat_rec_diff_365),
         conc_same = band(nat_conc_same), conc_diff = band(nat_conc_diff),
         hazard = relevel(factor(hazard), ref = "Flood"), log_gdp = log(gdp_pc))]
f_nat <- displacement ~ rec_same + rec_diff + conc_same + conc_diff + drought6_share + hazard + log_gdp + gov_eff | Country + Year
m_nat_rec <- fepois(f_nat, data = N, cluster = ~Country)      # record level: SM sensitivity
# main national specification: national reporting episodes (script 12g); covariates from the first record
E <- readRDS(file.path(out_dir, "national-episodes.rds"))
E <- merge(E, N[, .(first_event_ID = event_ID, iso3, drought6_share, log_gdp, gov_eff)], by = "first_event_ID")
E[, `:=`(rec_same = band(nat_rec_same_365), rec_diff = band(nat_rec_diff_365), conc_same = band(nat_conc_same),
         conc_diff = band(nat_conc_diff), hazard = relevel(factor(hazard), ref = "Flood"))]
m_nat <- fepois(f_nat, data = E, cluster = ~Country)

# output suffix: TEST, sensitivity hazards, non-primary radius (all main-model files keep their plain names)
out_tag <- paste0(if (single_only) "-single-only-TEST" else "", if (length(sens_haz)) paste0("-sens-", gsub(" ", "", tolower(paste(sens_haz, collapse = "-")))) else "",
                  if (R0 != 100) paste0("-r", R0) else "")
# ---- output ----------------------------------------------------------------------------------
print(etable(m_local, m_local_lr, m_local_log, m_nat, m_nat_rec, headers = c("Local", "Local + long-run density", "Local, log counts", "National episodes", "National records"), digits = 3, fitstat = ~ n + pr2))
tab <- rbind(
  data.table(model = "local", term = names(coef(m_local)), est = coef(m_local), se = se(m_local)),
  data.table(model = "local_lr", term = names(coef(m_local_lr)), est = coef(m_local_lr), se = se(m_local_lr)),
  data.table(model = "local_log", term = names(coef(m_local_log)), est = coef(m_local_log), se = se(m_local_log)),
  data.table(model = "national", term = names(coef(m_nat)), est = coef(m_nat), se = se(m_nat)),
  data.table(model = "national_records", term = names(coef(m_nat_rec)), est = coef(m_nat_rec), se = se(m_nat_rec)))
tab[, `:=`(irr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))]
fwrite(tab, file.path(out_dir, paste0("models-stage1-coefficients", out_tag, ".csv")))
saveRDS(list(local = m_local, local_lr = m_local_lr, local_log = m_local_log, national = m_nat, national_records = m_nat_rec, local_data = L, national_data = E, national_record_data = N),
        file.path(out_dir, paste0("models-stage1", out_tag, ".rds")))
cat("Local events used:", nobs(m_local), " of ", nrow(L), "| national episodes:", nobs(m_nat), "of", nrow(E), "| national records:", nobs(m_nat_rec), "of", nrow(N), "\n")
