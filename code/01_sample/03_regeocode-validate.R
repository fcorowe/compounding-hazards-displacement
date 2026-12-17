# 03_regeocode-validate.R — select and validate country-restricted re-geocodes.
# Input : $OUT_DIR/to_geocode.csv (rows flagged by 12b), $OUT_DIR/nominatim_results.csv (12c)
# Rule  : take the highest-ranked Nominatim candidate that lies within TOL_KM of the event's country
#         (Natural Earth 1:10m). National (Countrywide) records are reset to the country's
#         point-on-surface. Only place/administrative results are accepted. Locations naming another country
#         are 'cross-border'. Rows with no valid candidate are 'unresolved'. Both stay excluded.
# Output: $OUT_DIR/geocode-corrections.csv (fid, event_ID, Country, Location, lat_new, lon_new, status,
#         source, display_name, dist_old_km, dist_new_km) and a review list of unresolved rows.
suppressPackageStartupMessages({ library(sf); library(data.table); library(rnaturalearth); library(countrycode) })
out_dir <- Sys.getenv("OUT_DIR", "build"); TOL_KM <- as.numeric(Sys.getenv("TOL_KM", 25))
q  <- fread(file.path(out_dir, "to_geocode.csv"))
nr <- fread(file.path(out_dir, "nominatim_results.csv"))[!is.na(lat)]
w  <- st_make_valid(ne_countries(scale = 10, returnclass = "sf"))
w$iso3 <- ifelse(w$iso_a3_eh == "-99", w$adm0_a3, w$iso_a3_eh)
cm <- c("Kosovo" = "XKX", "Abyei Area" = "SDN", "Abyei" = "SDN", "Micronesia" = "FSM", "Virgin Islands (USA)" = "VIR")
q[, iso3 := countrycode(Country, "country.name", "iso3c", warn = FALSE, custom_match = cm)]
dist_to <- function(lat, lon, iso) {
  pg <- w[w$iso3 == iso, ]; if (!nrow(pg) || !is.finite(lon) || abs(lon) > 180) return(NA_real_)
  pg <- tryCatch(st_union(pg), error = function(e) { sf_use_s2(FALSE); on.exit(sf_use_s2(TRUE)); st_union(pg) })
  as.numeric(st_distance(st_sfc(st_point(c(lon, lat)), crs = 4326), pg)) / 1000
}
res <- rbindlist(lapply(seq_len(nrow(q)), function(i) {
  r <- q[i]; base <- r[, .(fid, event_ID, Country, Location, Geolocation.Type, event_name)]
  d_old <- dist_to(r$lat, r$lon, r$iso3)
  if (grepl("Countrywide", r$Geolocation.Type) && !grepl("Local|Regional", r$Geolocation.Type) ||
      tolower(trimws(r$Location)) == tolower(trimws(r$Country))) {
    pg <- w[w$iso3 == r$iso3, ]
    if (nrow(pg)) { p <- st_coordinates(st_point_on_surface(st_union(pg)))
      return(cbind(base, lat_new = p[2], lon_new = p[1], status = "corrected", source = "country point-on-surface",
                   display_name = r$Country, dist_old_km = d_old, dist_new_km = 0)) }
  }
  # a location naming another country is a cross-border record, not a geocoding error: keep excluded
  other <- countrycode(gsub("[()]", " ", r$Location), "country.name", "iso3c", warn = FALSE, custom_match = cm)
  if (!is.na(other) && !identical(other, r$iso3))
    return(cbind(base, lat_new = NA_real_, lon_new = NA_real_, status = "cross-border", source = paste("location names", other),
                 display_name = NA_character_, dist_old_km = d_old, dist_new_km = NA_real_))
  cand <- nr[fid == r$fid][order(rank)]
  # accept only places and administrative units (not buildings, embassies, shops, roads)
  cand <- cand[class %in% c("boundary", "place", "natural", "waterway", "landuse") &
                addresstype %in% c("state", "province", "region", "state_district", "county", "district", "municipality",
                                   "city", "town", "village", "city_district", "borough", "suburb", "island", "archipelago",
                                   "subregion", "department", "territory")]
  for (k in seq_len(nrow(cand))) {
    dn <- dist_to(cand$lat[k], cand$lon[k], r$iso3)
    if (!is.na(dn) && dn <= TOL_KM)
      return(cbind(base, lat_new = cand$lat[k], lon_new = cand$lon[k], status = "corrected",
                   source = paste0("nominatim ", cand$query[k], " rank ", cand$rank[k], " (", cand$addresstype[k], ")"),
                   display_name = cand$display_name[k], dist_old_km = d_old, dist_new_km = dn))
  }
  cbind(base, lat_new = NA_real_, lon_new = NA_real_, status = "unresolved",
        source = if (nrow(cand)) "candidates outside country" else "no candidate",
        display_name = if (nrow(cand)) cand$display_name[1] else NA_character_, dist_old_km = d_old, dist_new_km = NA_real_)
}))
fwrite(res, file.path(out_dir, "geocode-corrections.csv"))
fwrite(res[status == "unresolved"], file.path(out_dir, "geocode-unresolved-review.csv"))
print(res[, .N, by = .(status, type = Geolocation.Type)][order(status, -N)])
print(res[status == "corrected" & !grepl("point-on-surface", source)][sample(.N, min(.N, 10)), .(Country, Location, display_name = substr(display_name, 1, 60))])
print(res[status == "unresolved"][1:min(.N, 15), .(Country, Location, event_name = substr(event_name, 1, 50), source)])
