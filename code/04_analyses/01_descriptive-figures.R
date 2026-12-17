suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(fixest)
  library(scales)
})
out_dir <- Sys.getenv("OUT_DIR", "build")
source("code/05_figures/fig-style.R")
source("code/04_analyses/figure-data.R")
source("code/04_analyses/figure-one-inputs.R")
suppressPackageStartupMessages({library(sf); library(rnaturalearth)})
d   <- readRDS(file.path(out_dir, "analysis-sample.rds"))
evt <- readRDS(file.path(out_dir, "local-events.rds"))[in_core == TRUE]
M   <- readRDS(file.path(out_dir, "models-stage1.rds")); L <- M$local_data; N <- M$national_data
w <- ne_countries(scale = 110, returnclass = "sf"); w <- w[w$admin != "Antarctica", ]
pts <- d[in_core == TRUE & precision == "Local" & is.finite(lon), .(lon, lat, hazard, disp = pmax(Internal.Displacements, 1))]
setorder(pts, disp)                                       # largest drawn last
ev_all <- d[in_core == TRUE, .(hazard = hazard[1], region = World.Region[1], disp = Internal.Displacements_original[1]), by = event_ID]
ex_id <- as.integer(Sys.getenv("FIG1_FOCAL_ID", NA_character_))
if (is.na(ex_id) || !ex_id %in% d$event_ID)
  stop("Set FIG1_FOCAL_ID to the schematic's focal flood in the restricted input bundle.")
ex <- d[event_ID == ex_id][1]
stopifnot(ex$hazard == "Flood")
nb <- d[in_core == TRUE & precision == "Local" & event_ID != ex_id & is.finite(lon)]
hav <- function(a, b, c, e) { h <- sin((c - a) * pi / 360)^2 + cos(a * pi / 180) * cos(c * pi / 180) * sin((e - b) * pi / 360)^2; 2 * 6371.0088 * asin(sqrt(pmin(1, h))) }
nb[, `:=`(km = hav(ex$lat, ex$lon, lat, lon), dt = as.integer(date - ex$date))]
nb <- nb[km <= 160 & dt >= -400 & dt <= 45][, .(km = min(km), hazard = hazard[1]), by = .(event_ID, dt)]
hz <- evt[, .N, by = .(hazard, band = dash(rec_same_365_100_band))][, share := N / sum(N), by = hazard]
hist_y <- evt[Year >= 2013, .(same = mean(rec_same_365_100 > 0), diff = mean(rec_diff_365_100 > 0), n = .N), by = Year]
hist_y <- melt(hist_y, id.vars = c("Year", "n"), variable.name = "type", value.name = "share")
yr <- d[in_core == TRUE, .(hazard = hazard[1], Year = Year[1], disp = Internal.Displacements_original[1]), by = event_ID][, hazard := factor(hazard, levels = rev(names(HZ)))]
cov <- d[in_core == TRUE, .(hazard = hazard[1], Year = Year[1], Country = Country[1]), by = event_ID]
cy <- cov[, .(countries = uniqueN(Country)), by = Year]

write_map(pts, w)
put("fig1", "countries", data.table(wkt = st_as_text(st_geometry(w), digits = 17)))
put("fig1", "composition", ev_all[, .(events = .N, disp = sum(disp)), by = .(region, hazard)])
write_schematic(nb)
put("fig1", "bands", hz)
put("fig1", "history", hist_y)
write_annual(yr[, .(disp = sum(disp) / 1e6), by = .(Year, hazard)],
             cov[, .N, by = .(Year, hazard)])
put("figS-coverage", "countries", cy)
put("figS-coverage", "records", cov[, .N, by = .(Year, hazard)])
rhs <- "rec_same + rec_diff + conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water | Country^Year"
m_p <- M$local
m_o <- feols(as.formula(paste("log(displacement) ~", rhs)), L, cluster = ~Country)
tidy <- function(m, lab) { b <- coef(m); s <- se(m); data.table(term = names(b), est = b, lo = b - 1.96 * s, hi = b + 1.96 * s, estimand = lab) }
cf <- rbind(tidy(m_p, names(EST)[1]), tidy(m_o, names(EST)[2]))
SC <- c("Local (disaster, 100 km)" = "#2a78d6", "National (nationally recorded disaster)" = "#eb6834")
m_n <- M$national
cn <- rbind(tidy(m_p, names(SC)[1]), tidy(m_n, names(SC)[2]))

put("fig2", "coefficients", cf[grepl("^(rec_|conc_|drought6)", term)])
put("fig6", "coefficients", cn[grepl("^(rec_|conc_)", term)])
