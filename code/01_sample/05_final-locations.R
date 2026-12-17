# 05_final-locations.R — analysis location table after all geocoding decisions.
# One row per (record, location) used in the analysis. Master GeoPackage is not modified.
#   original    : location as geocoded in the master (not flagged)
#   corrected   : re-geocoded coordinates (12d/12e), with corrected country where IDMC erred
#                 Iguazu River -> Misiones (AR); Uruguay River -> Artigas, Salto, Paysandu, Rio Negro, Soriano (UY)
#          non-geographic names, unresolved rows. Records left with no in-country Local location
#          are flagged national_reclass and enter the national model.
# Output: $OUT_DIR/final-locations.csv, $OUT_DIR/final-records.csv
suppressPackageStartupMessages({ library(sf); library(data.table) })
popmove <- Sys.getenv("DATA_DIR", "restricted"); out_dir <- Sys.getenv("OUT_DIR", "build")
g  <- st_read(file.path(popmove, "outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg"), quiet = TRUE)
xy <- st_coordinates(g)
d  <- data.table(fid = seq_len(nrow(g)), event_ID = g$event_ID, Country = g$Country, Location = g$Location,
                 Geolocation.Type = g$Geolocation.Type, Year = g$Year, date = as.IDate(g$Event.Date..Start.),
                 Hazard.Type = g$Hazard.Type, Hazard.Sub.Type = g$Hazard.Sub.Type,
                 displacement = g$Internal.Displacements_original, location_count = g$location_count, lon = xy[, 1], lat = xy[, 2])
gf <- fread(file.path(out_dir, "geocode-final.csv"))
rv <- fread(file.path(out_dir, "geocode-river-expansion.csv"))
d <- merge(d, gf[, .(fid, gstatus = status, lat_new, lon_new, country_new)], by = "fid", all.x = TRUE)
d[is.na(gstatus), gstatus := "original"]
d[gstatus == "corrected", `:=`(lat = lat_new, lon = lon_new, Country = country_new)]
river <- d[gstatus == "river"]
exp <- merge(river[, !c("lat", "lon", "lat_new", "lon_new", "country_new")], rv[, .(fid, province, lat, lon)], by = "fid", allow.cartesian = TRUE)
exp[, `:=`(Location = province, gstatus = "river", province = NULL)]
exp[, fid := 100000L + fid * 10L + seq_len(.N), by = event_ID]   # synthetic location ids, not master fids
keep <- d[gstatus %in% c("original", "corrected")][, !c("lat_new", "lon_new", "country_new")]
loc <- rbind(keep, exp, fill = TRUE)
loc[, `:=`(n_locations_final = .N), by = event_ID]
# hazard scope as in script 12
loc[, hazard := fcase(Hazard.Type == "Flood", "Flood", Hazard.Type == "Storm", "Storm", Hazard.Type == "Wildfire", "Wildfire",
  Hazard.Type == "Mass Movement" & Hazard.Sub.Type == "Landslide/Wet Mass Movement", "Landslide",
  Hazard.Type == "Extreme Temperature" & Hazard.Sub.Type == "Cold Wave", "Cold wave", Hazard.Type == "Wave Action", "Wave action",
  default = NA_character_)]
fwrite(loc, file.path(out_dir, "final-locations.csv"))
# record-level summary: which records lost all Local locations
recs <- d[, .(Country = Country[1], Year = Year[1], hazard_type = Hazard.Type[1], displacement = displacement[1],
              n_local_orig = sum(Geolocation.Type == "Local"),
              n_dropped = sum(gstatus %in% c("foreign", "nongeographic", "unresolved") & Geolocation.Type == "Local")), by = event_ID]
recs <- merge(recs, loc[Geolocation.Type == "Local", .(n_local_final = .N), by = event_ID], by = "event_ID", all.x = TRUE)
recs[is.na(n_local_final), n_local_final := 0L]
recs <- merge(recs, loc[, .(n_final = .N), by = event_ID], by = "event_ID", all.x = TRUE); recs[is.na(n_final), n_final := 0L]
# no in-country location left: Local records that lost all Local locations, or records that lost every row
recs[, national_reclass := (n_local_orig > 0 & n_local_final == 0) | n_final == 0]
fwrite(recs, file.path(out_dir, "final-records.csv"))
cat("locations:", nrow(loc), "| by status:", paste(loc[, .N, by = gstatus][, paste(gstatus, N)], collapse = "; "),
    "| records reclassified national:", recs[national_reclass == TRUE, .N], "(", round(recs[national_reclass == TRUE, sum(displacement)] / 1e6, 2), "M )\n")
