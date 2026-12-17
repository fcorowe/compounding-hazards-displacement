# 04_geocode-second-pass.R — final geocode resolution.
# Combines the first pass (12d) with explicit, reviewable rules for the remaining rows
# (outputs/analysis-sample/geocode-second-pass-rules.csv):
#   geocode       : explicit query (12e queries: nominatim_second_pass.csv), rank-1 result, validated
#                   within TOL_KM of the (possibly corrected) country, incl. Somaliland for Somalia,
#                   overseas territories for France, Crimea for Ukraine (IDMC recording convention)
#   foreign       : location lies in another country of a multi-country IDMC record -> dropped from
#                   this record (it does not describe where this country's displacement occurred)
#   nongeographic : storm name, sea or macro-region -> no sub-national location; dropped
#   river         : river name -> treated as no sub-national location pending review
# First-pass 'cross-border' rows are treated as 'foreign'. Events left with no in-country
# location become national records in the analysis (script 12).
# Output: $OUT_DIR/geocode-final.csv (fid, status, lat_new, lon_new, country_new, source, note)
suppressPackageStartupMessages({ library(sf); library(data.table); library(rnaturalearth); library(countrycode) })
out_dir <- Sys.getenv("OUT_DIR", "build"); TOL_KM <- as.numeric(Sys.getenv("TOL_KM", 50))
first <- fread(file.path(out_dir, "geocode-corrections.csv"))
rules <- fread(file.path(out_dir, "geocode-second-pass-rules.csv"))
sp    <- fread(file.path(out_dir, "nominatim_second_pass.csv"))[rank == 1]
w <- st_make_valid(ne_countries(scale = 10, returnclass = "sf"))
w$iso3 <- ifelse(w$iso_a3_eh == "-99", w$adm0_a3, w$iso_a3_eh)
extra <- list(SOM = c("SOM", "SOL", "SOX"), FRA = c("FRA", "NCL", "PYF", "WLF", "SPM", "BLM", "MAF", "ATF", "GUF", "GLP", "MTQ", "REU", "MYT"),
              UKR = c("UKR", "RUS"))   # Crimea: Natural Earth polygon assignment varies; IDMC records it under Ukraine
cm <- c("Kosovo" = "XKX", "Abyei Area" = "SDN", "Abyei" = "SDN", "Micronesia" = "FSM", "Virgin Islands (USA)" = "VIR")
poly <- function(iso) { codes <- if (!is.null(extra[[iso]])) extra[[iso]] else iso
  p <- w[w$iso3 %in% codes | w$adm0_a3 %in% codes, ]; if (!nrow(p)) NULL else p }
dist_to <- function(lat, lon, iso) { p <- poly(iso); if (is.null(p)) return(NA_real_)
  pu <- tryCatch(st_union(p), error = function(e) { sf_use_s2(FALSE); on.exit(sf_use_s2(TRUE)); st_union(p) })
  as.numeric(st_distance(st_sfc(st_point(c(lon, lat)), crs = 4326), pu)) / 1000 }

fin <- first[, .(fid, event_ID, Country, Location, Geolocation.Type, status, lat_new, lon_new,
                 country_new = Country, source, note = NA_character_)]
fin[status == "cross-border", `:=`(status = "foreign", note = "first pass: location names another country")]
for (i in seq_len(nrow(rules))) {
  r <- rules[i]; j <- which(fin$fid == r$fid); if (!length(j)) next
  if (r$action == "geocode") {
    h <- sp[fid == r$fid]
    cn <- if (nzchar(r$country_override)) r$country_override else fin$Country[j]
    iso <- countrycode(cn, "country.name", "iso3c", warn = FALSE, custom_match = cm)
    dk <- if (nrow(h)) dist_to(h$lat, h$lon, iso) else NA_real_
    if (nrow(h) && ((!is.na(dk) && dk <= TOL_KM) || grepl(cn, h$display_name, fixed = TRUE))) {   # small islands may be missing from Natural Earth
      fin[j, `:=`(status = "corrected", lat_new = h$lat, lon_new = h$lon, country_new = cn,
                  source = paste0("second pass: ", h$query, " (", h$addresstype, ")"), note = r$note)]
    } else fin[j, `:=`(status = "unresolved", note = paste("second pass failed:", r$note))]
  } else {
    fin[j, `:=`(status = c(foreign = "foreign", nongeographic = "nongeographic", river = "river")[[r$action]],
                lat_new = NA_real_, lon_new = NA_real_, note = r$note)]
  }
}
fin[, review := grepl("REVIEW", note)]
fwrite(fin, file.path(out_dir, "geocode-final.csv"))
print(fin[, .N, by = status][order(-N)])
cat("country corrections:", fin[country_new != Country, .N], "| flagged for review:", fin[review == TRUE, .N], "\n")
print(fin[status == "unresolved", .(fid, Country, Location, note)])
