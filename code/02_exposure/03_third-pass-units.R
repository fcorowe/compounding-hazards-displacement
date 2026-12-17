# 03_third-pass-units.R — covariate units whose footprint changes with the third-pass corrections.
# A unit is a single-location event (r<fid>) or a multi-location event union (e<event_ID>), as in script 16 (key_of).
# Every Local in-scope event containing a corrected fid gets its unit recomputed with full covariates (full = 1).
# Output: $OUT_DIR/units-third-pass.csv (unit_id, kind, epoch, full, lat, lon; one row per location) for scripts 17 and 19.
suppressPackageStartupMessages(library(data.table))
out_dir <- Sys.getenv("OUT_DIR", "build")
d  <- readRDS(file.path(out_dir, "analysis-sample.rds"))
ev <- readRDS(file.path(out_dir, "local-events.rds"))
tp <- fread(file.path(out_dir, "geocode-third-pass-approved.csv"))
loc <- d[precision == "Local" & !geocode_error & (in_core | in_sens)]
hit <- unique(loc[fid %in% tp$fid, event_ID])
u <- merge(loc[event_ID %in% hit, .(event_ID, fid, lat, lon)], ev[, .(event_ID, epoch, n_locations, fid_single)], by = "event_ID")
u[, `:=`(unit_id = fifelse(n_locations == 1, paste0("r", fid_single), paste0("e", event_ID)), kind = fifelse(n_locations == 1, "record", "event"), full = 1L)]
U <- unique(u[, .(unit_id, kind, epoch, full, lat, lon)])
fwrite(U, file.path(out_dir, "units-third-pass.csv"))
cat("events touched:", length(hit), "| units:", uniqueN(U$unit_id), "| location rows:", nrow(U), "\n"); print(U[, .N, by = kind])
