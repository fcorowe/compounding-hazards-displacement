# 01_geocode-country-check.R — flag event locations that fall outside the event's country.
# A location is flagged when its point lies more than TOL_KM from the polygon of the country IDMC
# records for the event (Natural Earth 1:10m admin-0; tolerance absorbs coastal points and small islands).
# Output: $OUT_DIR/geocode-country-check.csv (fid, event_ID, Country, Location, iso3, dist_km, outside_country)
suppressPackageStartupMessages({ library(sf); library(data.table); library(rnaturalearth); library(countrycode) })
popmove <- Sys.getenv("DATA_DIR", "restricted"); out_dir <- Sys.getenv("OUT_DIR", "build")
TOL_KM <- as.numeric(Sys.getenv("TOL_KM", 50))
g <- st_read(file.path(popmove, "outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg"), quiet = TRUE)
g$fid <- seq_len(nrow(g))
g <- g[is.finite(st_coordinates(g)[, 1]) & abs(st_coordinates(g)[, 1]) <= 180, ]
w <- st_make_valid(ne_countries(scale = 10, returnclass = "sf"))
w$iso3 <- ifelse(w$iso_a3_eh == "-99", w$adm0_a3, w$iso_a3_eh)
cm <- c("Kosovo" = "XKX", "Abyei Area" = "SDN", "Abyei" = "SDN", "Micronesia" = "FSM", "Virgin Islands (USA)" = "VIR")
g$iso3 <- countrycode(g$Country, "country.name", "iso3c", warn = FALSE, custom_match = cm)
sf_use_s2(TRUE)
dist <- rep(NA_real_, nrow(g))
for (iso in unique(na.omit(g$iso3))) {
  pg <- w[w$iso3 == iso, ]; if (!nrow(pg)) next
  ii <- which(g$iso3 == iso)
  pg <- tryCatch(st_union(st_make_valid(pg)), error = function(e) { sf_use_s2(FALSE); on.exit(sf_use_s2(TRUE)); st_union(st_make_valid(pg)) })
  dist[ii] <- as.numeric(st_distance(g[ii, ], pg)) / 1000
}
res <- data.table(fid = g$fid, event_ID = g$event_ID, Country = g$Country, Location = g$Location,
                  Geolocation.Type = g$Geolocation.Type, iso3 = g$iso3, dist_km = round(dist, 1))
res[, outside_country := !is.na(dist_km) & dist_km > TOL_KM]
fwrite(res, file.path(out_dir, "geocode-country-check.csv"))
cat("checked", nrow(res), "| no country polygon:", sum(is.na(res$dist_km)), "| outside (>", TOL_KM, "km):", sum(res$outside_country), "\n")
print(res[outside_country == TRUE, .N, by = Geolocation.Type])
print(res[outside_country == TRUE][order(-dist_km)][1:12, .(event_ID, Country, Location, dist_km)])
print(unique(res[is.na(dist_km), Country]))

# ---- rows to re-geocode: flagged rows plus corrupt coordinates, with IDMC event names ----------
suppressPackageStartupMessages(library(readxl))
raw <- as.data.table(read_excel(file.path(popmove, "inputs/internal-displacements/Raw_Data_IDMC_GIDD_Disasters_Internal_Displacements.xlsx")))
raw[, event_ID := .I]                                      # event_ID = row order of the raw GIDD extract (verified)
g_all <- st_read(file.path(popmove, "outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg"), quiet = TRUE)
xy <- st_coordinates(g_all)
all <- data.table(fid = seq_len(nrow(g_all)), event_ID = g_all$event_ID, Country = g_all$Country, Location = g_all$Location,
                  Geolocation.Type = g_all$Geolocation.Type, lon = xy[, 1], lat = xy[, 2])
flag <- all[fid %in% res[outside_country == TRUE, fid] | !is.finite(lon) | abs(lon) > 180]
q <- merge(flag, raw[, .(event_ID, event_name = `Event Name`)], by = "event_ID")
q[, iso2 := countrycode(Country, "country.name", "iso2c", warn = FALSE,
                        custom_match = c("Kosovo" = "XK", "Abyei Area" = "SD", "Abyei" = "SD", "Micronesia" = "FM", "Virgin Islands (USA)" = "VI"))]
q[, loc_clean := trimws(gsub("[()]", " ", Location))]
fwrite(q, file.path(out_dir, "to_geocode.csv"))
cat("rows to re-geocode:", nrow(q), "\n")
