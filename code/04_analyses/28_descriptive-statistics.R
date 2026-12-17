# Use the restricted exports created by 03_export-analysis.R.
suppressPackageStartupMessages(library(data.table))
records <- file.path(Sys.getenv("OUT_DIR", "build"), "analysis")
if (!dir.exists(records)) stop("Restricted exports required. See docs/restricted-inputs.md.")
events <- fread(file.path(records, "events.csv"))
points <- fread(file.path(records, "locations.csv"))[precision == "Local"]
local <- events[precision == "Local"]
model <- events[local_input == TRUE]
stopifnot(!anyDuplicated(events$event_ID), !anyDuplicated(points$fid),
          setequal(local$event_ID, points$event_ID), nrow(model) == 13486)
stat <- function(section, quantity, value) {
  stopifnot(length(value) == 1L, is.finite(value))
  data.table(section, quantity, value = as.numeric(value))
}
cutoff <- quantile(local$displacement, .99)
large <- local[displacement >= cutoff]
five <- c("India", "Philippines", "China", "Pakistan", "Bangladesh")
points[, reuse := uniqueN(event_ID) - 1L, by = .(round(lat, 3), round(lon, 3))]
coarse <- points[, .(coarse = max(reuse) >= 5L), by = event_ID]
m <- merge(model, coarse, by = "event_ID")
stopifnot(nrow(m) == nrow(model))
curves <- fread("results/tables/moderation-curves.csv")[estimand == "OLS"]
density <- expm1(model$lr_density)
out <- rbindlist(list(
  stat("Fig. 1", "Displacements", sum(events$displacement)),
  stat("Fig. 1", "Flood and storm share (%)", 100*events[hazard %in% c("Flood","Storm"), sum(displacement)]/sum(events$displacement)),
  stat("Fig. 1", "Local median", median(local$displacement)),
  stat("Fig. 1", "Local 99th percentile", cutoff),
  stat("Fig. 1", "Events at or above threshold", nrow(large)),
  stat("Fig. 1", "Share of local displacement (%)", 100*sum(large$displacement)/sum(local$displacement)),
  stat("Fig. 1", "Five-country share of largest (%)", 100*large[Country %in% five, sum(displacement)]/sum(large$displacement)),
  stat("Fig. 1", "Local preceding same type (%)", 100*mean(local$rec_same_365_100 > 0)),
  stat("Fig. 1", "Local five or more (%)", 100*mean(local$rec_same_365_100 >= 5)),
  curves[, stat("Fig. 5", paste("Minimum typical ratio",moderator), min(irr)), by = moderator][, .(section,quantity,value)],
  stat("Fig. 6", "National record displacements", events[national_input == TRUE, sum(displacement)]),
  stat("S3", "Coarse events (%)", 100*mean(m$coarse)),
  stat("S3", "Displacements in coarse events (%)", 100*m[coarse == TRUE,sum(displacement)]/sum(m$displacement)),
  stat("S3", "Preceding same type among coarse (%)", 100*m[coarse == TRUE,mean(rec_same_365_100 > 0)]),
  stat("S3", "Preceding same type among other (%)", 100*m[coarse == FALSE,mean(rec_same_365_100 > 0)]),
  stat("S4", "Multiple locations", model[n_locations > 1,.N]),
  stat("S5", "Same count mean", mean(model$rec_same_365_100)),
  stat("S5", "Same count median", median(model$rec_same_365_100)),
  stat("S5", "Same count maximum", max(model$rec_same_365_100)),
  stat("S5", "Different count maximum", max(model$rec_diff_365_100)),
  stat("S5", "Count correlation", cor(model$rec_same_365_100,model$rec_diff_365_100)),
  stat("S10", "Density median", median(density)),
  stat("S10", "Density 90th percentile", quantile(density,.9)),
  stat("S10", "Density maximum", max(density)),
  stat("S10", "Density and same count correlation", cor(density,model$rec_same_365_100)),
  model[, stat("S13", paste("Date precision",ifelse(nzchar(idmc_raw_date_accuracy),idmc_raw_date_accuracy,"unknown")), .N),
        by = idmc_raw_date_accuracy][, .(section,quantity,value)],
  stat("S13", "Month-dated displacement (%)", 100*model[idmc_raw_date_accuracy == "Month",sum(displacement)]/sum(model$displacement))
))
fwrite(out, file = "")
