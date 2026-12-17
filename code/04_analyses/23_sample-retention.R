# Sample counts for the country-year and place fixed-effect models.
# Run with the R reproduction environment from the repository root.
suppressPackageStartupMessages({library(data.table); library(fixest)})
setFixest_nthreads(1)
setDTthreads(1)
out <- Sys.getenv("OUT_DIR", "build")
root <- file.path(Sys.getenv("OUT_DIR"), "coauthor")
read_input <- function(stem) readRDS(file.path(out,paste0(stem,".rds")))
L <- read_input("models-stage1")$local_data
D <- read_input("analysis-sample")
points <- D[in_core & precision == "Local" & !geocode_error]
ids <- unique(points$event_ID)
nat <- read_input("national-sample")
stopifnot(length(ids)==13488, nrow(nat)==1875, setequal(nat$event_ID,D[in_core & national_record,event_ID]),
          all(L$event_ID %in% ids),!anyDuplicated(L$event_ID),all(L$pop > 0),all(L$displacement > 0))
p <- points[match(L$event_ID, event_ID)]
L[, cell := paste(floor(p$lat),floor(p$lon))]
L[, cy := paste(Country,Year)]
L[, prior := as.integer(rec_same_365_100 + rec_diff_365_100 >= 1)]
controls <- "conc_same + conc_diff + drought6 + hazard + log_pop + young + old + rdi + urban + water"
complete <- which(complete.cases(L[, c("prior","cy","cell","World.Region",strsplit(controls," + ",fixed=TRUE)[[1]]), with=FALSE]))
prune <- function(place) {
  idx <- complete
  repeat {
    x <- L[idx]
    x[, keep := .N>1,by=cy]
    if (place) x[, keep := keep & .N>1,by=cell]
    if (all(x$keep)) return(idx)
    idx <- idx[x$keep]
  }
}
a <- prune(FALSE)
b <- prune(TRUE)
stopifnot(length(a)==13063,length(b)==11681,uniqueN(L$cell[b])==1577)
flow <- rbindlist(lapply(list(a,b),function(j)
  data.table(local=length(ids), model_input=nrow(L), incomplete=nrow(L)-length(complete),
             singletons=length(complete)-length(j), retained=length(j), countries=uniqueN(L$Country[j]),
             country_years=uniqueN(L$cy[j]), cells=uniqueN(L$cell[j]))))
flow[, fe:=c("country_year","country_year_cell")]
fwrite(flow,file.path(root,"task-c/retention.csv"))
