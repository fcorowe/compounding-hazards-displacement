# 16_national-episodes.R — national reporting episodes for the national model.
# IDMC often splits one country-level episode (a storm season, a prolonged flood) into several national
# records issued as successive updates. Within country-by-year comparisons a national record that coexists
# with many concurrent records of the same hazard then carries only a fragment of the episode, so the
# concurrent band captures how reporting is partitioned rather than how hazards compound.
# Rule: within a country and hazard type, national records are chained into one episode when consecutive
# start dates are no more than CONC_DAYS (30) apart (single linkage). Episode displacement is the sum of its
# records; its date is the first record's start date. Exposure histories are recomputed at the episode level
# against all other core records in the country (local and national), excluding the episode's own records:
#   concurrent = start within [first - 30, last + 30] days; recurrence = start 31-365 days before the first.
# Inputs : $OUT_DIR/analysis-sample.rds, $OUT_DIR/national-sample.rds (script 12)
# Output : $OUT_DIR/national-episodes.rds (one row per episode; first_event_ID links to record-level covariates)
suppressPackageStartupMessages(library(data.table))
out_dir <- Sys.getenv("OUT_DIR", "build"); CONC_DAYS <- 30L
d   <- readRDS(file.path(out_dir, "analysis-sample.rds"))
nat <- readRDS(file.path(out_dir, "national-sample.rds"))
setorder(nat, Country, hazard, date)
nat[, gap := as.integer(date - shift(date)), by = .(Country, hazard)]
nat[, episode := cumsum(is.na(gap) | gap > CONC_DAYS), by = .(Country, hazard)]
nat[, episode_id := sprintf("%s|%s|%03d", Country, hazard, episode)]
ep <- nat[, .(first_event_ID = event_ID[1], n_records = .N, World.Region = World.Region[1], Year = year(date[1]),
              date = date[1], date_last = date[.N], epoch = epoch[1], displacement = sum(displacement),
              members = list(event_ID)), by = .(episode_id, Country, hazard)]
allc <- d[in_core == TRUE, .(date = date[1], hazard = hazard[1], Country = Country[1]), by = event_ID]
mem <- ep[, .(event_ID = unlist(members)), by = episode_id]
h <- allc[ep, on = .(Country), allow.cartesian = TRUE,
          .(episode_id = i.episode_id, event_ID = x.event_ID, same = x.hazard == i.hazard,
            d0 = as.integer(i.date) - as.integer(x.date), d1 = as.integer(x.date) - as.integer(i.date_last))]
h <- h[!mem, on = .(episode_id, event_ID)]
h <- h[, .(nat_conc_same = sum(d0 <= CONC_DAYS & d1 <= CONC_DAYS & same), nat_conc_diff = sum(d0 <= CONC_DAYS & d1 <= CONC_DAYS & !same),
           nat_rec_same_365 = sum(d0 > CONC_DAYS & d0 <= 365 & same), nat_rec_diff_365 = sum(d0 > CONC_DAYS & d0 <= 365 & !same)),
       by = episode_id]
ep <- merge(ep, h, by = "episode_id", all.x = TRUE)
for (v in grep("^nat_", names(ep), value = TRUE)) set(ep, which(is.na(ep[[v]])), v, 0L)
ep[, members := NULL]
saveRDS(ep, file.path(out_dir, "national-episodes.rds"))
cat(sprintf("national records %d -> episodes %d (multi-record episodes %d, holding %d records); displacement conserved: %s\n",
            nrow(nat), nrow(ep), ep[n_records > 1, .N], ep[n_records > 1, sum(n_records)],
            isTRUE(all.equal(sum(nat$displacement), sum(ep$displacement)))))
print(ep[, .N, by = .(n_records = pmin(n_records, 5))][order(n_records)])
