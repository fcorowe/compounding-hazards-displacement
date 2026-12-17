# Export the complete descriptive universe. Membership flags identify the fitted samples.
suppressPackageStartupMessages({library(data.table); library(fixest)})
root <- Sys.getenv("OUT_DIR", "build")
aux <- file.path(Sys.getenv("DATA_DIR", "restricted"), "audit")
read_fit <- function(stem) readRDS(file.path(root, paste0(stem, ".rds")))
d <- read_fit("analysis-sample")[in_core == TRUE]
M <- read_fit("models-stage1")
L <- M$local_data
E <- read_fit("local-events")[in_core == TRUE]
X <- d[, .(Country = Country[1], Year = Year[1], region = World.Region[1], date = date[1],
           hazard = hazard[1], subtype = Hazard.Sub.Type[1], precision = precision[1],
           displacement = Internal.Displacements_original[1], n_locations = .N,
           first_lon = lon[1], first_lat = lat[1], first_fid = fid[1]), by = event_ID]
# Only exact verified links are treated as provider identifiers.
links <- unique(fread(file.path(aux, "idmc-match.csv"),
                      select = c("event_ID", "idmc_event_id", "record_match_status")))
links[record_match_status != "verified", idmc_event_id := NA]
acc <- unique(fread(file.path(aux, "date-proposals.csv"),
                    select = c("event_ID", "idmc_raw_date_accuracy")), by = "event_ID")
acc[idmc_raw_date_accuracy == "", idmc_raw_date_accuracy := NA_character_]
counts <- E[, .(event_ID, rec_same_365_100, rec_diff_365_100, conc_same_30_100, conc_diff_30_100,
                rec_same = rec_same_365_100_band, rec_diff = rec_diff_365_100_band,
                conc_same = conc_same_30_100_band, conc_diff = conc_diff_30_100_band)]
controls <- L[, .(event_ID, pop, log_pop, young, old, rdi, urban, rural, water,
                  hc_logmin, hc_share60, edu_index, edu_msch, edu_cov, lr_density)]
dry <- read_fit("antecedent-drought-events")[, .(event_ID, spei6 = spei06_100,
    drought6 = spei06_100_drought, drought3 = spei03_100_drought, drought12 = spei12_100_drought)]
N <- M$national_record_data[, .(event_ID, nat_conc_same, nat_conc_diff, nat_rec_same_365,
                                 nat_rec_diff_365, log_gdp, gov_eff, drought6_share)]
for (y in list(links, acc, counts, controls, dry, N)) {
  stopifnot(!anyDuplicated(y$event_ID))
  X <- merge(X, y, by = "event_ID", all.x = TRUE)
}
X[, `:=`(local_input = event_ID %in% L$event_ID, local_fit = event_ID %in% L[obs(M$local), event_ID],
         national_input = event_ID %in% N$event_ID)]
P <- M$national_data
P[, national_fit := seq_len(.N) %in% obs(M$national)]
# Use the approved coordinates for the restricted location export.
Z <- d[, .(event_ID, fid, row_id, precision, lon, lat, allocated = Internal.Displacements)]
stopifnot(nrow(X) == 15822, !anyDuplicated(X$event_ID), nrow(P) == 1447,
          !anyDuplicated(P$episode_id), sum(X$local_fit) == 13063, sum(X$local_input) == 13486,
          sum(X$national_input) == 1875, sum(P$n_records) == 1875,
          sum(P$displacement) == sum(X[national_input == TRUE, displacement]),
          nrow(Z) == 20304, !anyDuplicated(Z$fid), all(X$first_fid %in% Z$fid))
target <- file.path(root, "analysis")
dir.create(target, recursive = TRUE, showWarnings = FALSE)
# Keep all record-level exports in the local build directory.
fwrite(X[local_input == TRUE, .(event_ID, edu_index, edu_msch)], file.path(target, "education.csv"))
X[, c("edu_index", "edu_msch") := NULL]
fwrite(X, file.path(target, "events.csv"))
fwrite(Z, file.path(target, "locations.csv"))
fwrite(P, file.path(target, "national-episodes.csv"))
