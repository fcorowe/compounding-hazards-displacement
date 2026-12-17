# Reconstruct the approved geocodes from private review files.
# Keep this intermediate and all review decisions outside the public data.
suppressPackageStartupMessages(library(data.table))
G <- Sys.getenv("GEO")   # data/geocoding
out <- Sys.getenv("OUTFILE")
parse_dms <- function(s) {
  # The archived sheet contains legacy degree symbols in decimal coordinates.
  s <- trimws(iconv(as.character(s), from = "UTF-8", to = "ASCII", sub = ""))
  if (is.na(s) || s == "") return(NA_real_)
  v <- as.numeric(gsub("[^0-9.\\-]", "", s)); if (grepl("[SsWw]\\s*$", s)) v <- -abs(v); v }
L <- list()
a <- fread(file.path(G, "audit-2026-10-30/correction-approvals.csv"))
a[decision == "" | is.na(decision), decision := fifelse(review_priority %like% "^C", "approve", decision)]
L[[1]] <- rbind(a[decision == "approve", .(fid, lat = lat_new, lon = lon_new, location_label = NA_character_, layer = "1 first sheet approve", note = "")],
                a[decision == "edit", .(fid, lat = as.numeric(lat_edit), lon = as.numeric(lon_edit), location_label = NA_character_, layer = "1 first sheet edit", note = "")])
b <- fread(file.path(G, "audit2-2026-10-31/approvals-template.csv"))[decision == "edit"]
L[[2]] <- b[, .(fid, lat = sapply(lat_edit, parse_dms), lon = sapply(lon_edit, parse_dms), location_label = NA_character_, layer = "2 audit-2 edit", note = "")]
f <- fread(file.path(G, "audit2-2026-10-31/flagged-location-resolutions_30-10-2026.csv"))[approve == "yes"]
L[[3]] <- f[, .(fid, lat = lat_recommended, lon = lon_recommended, location_label = NA_character_, layer = paste("3 flagged:", action), note = "")]
approvals <- fread(Sys.getenv("NINE_APPROVALS"), select = "fid")
stopifnot(nrow(approvals) == 6L, !anyNA(approvals$fid), !anyDuplicated(approvals$fid))
n9 <- fread(file.path(G, "audit2-2026-10-31/nine-location-resolutions_30-10-2026.csv"))[fid %in% approvals$fid]
stopifnot(nrow(n9) == nrow(approvals), setequal(n9$fid, approvals$fid))
L[[4]] <- n9[, .(fid, lat = lat_recommended, lon = lon_recommended, location_label = NA_character_, layer = paste("4 nine-location:", action), note = "")]
t3 <- fread(file.path(G, "audit2-2026-10-31/three-reference-resolutions_30-10-2026.csv"))
t3 <- t3[!is.na(lat_proposed)]
L[[5]] <- t3[, .(fid, lat = lat_proposed, lon = lon_proposed, location_label = fifelse(proposed_location != original_location & proposed_location != "", proposed_location, NA_character_),
                 layer = paste("5 three-reference:", action), note = "")]
A <- rbindlist(L, fill = TRUE)[, ord := as.integer(substr(layer, 1, 1))]
stopifnot(!anyNA(A$lat), !anyNA(A$lon), all(abs(A$lat) <= 90), all(abs(A$lon) <= 180))
F <- A[order(fid, ord)][, .SD[.N], by = fid]
fwrite(F[, .(fid, lat, lon, location_label, layer, note)], out)
cat("Approved locations:", nrow(F), "\n")
