# Frozen footprint, changed temporal summaries only. Run at repository root.
suppressPackageStartupMessages({library(terra);library(data.table);library(fixest)})
setDTthreads(1)
dest <- file.path(Sys.getenv("OUT_DIR"), "coauthor/task-d")
spei_dir <- Sys.getenv("SPEI_DIR")
out <- Sys.getenv("OUT_DIR")
read_input <- function(stem) readRDS(file.path(out,paste0(stem,".rds")))
hash <- function(f) strsplit(system2("shasum", c("-a","256",shQuote(f)), stdout=TRUE)," ")[[1]][1]
meta <- rbindlist(lapply(c("06","12"),function(k){
  f <- file.path(spei_dir,paste0("spei",k,".nc"))
  nc <- ncdf4::nc_open(f)
  on.exit(ncdf4::nc_close(nc))
  a <- ncdf4::ncatt_get(nc,0)
  sha <- hash(f)
  stopifnot(a$version=="2.10.0",grepl(paste0(as.integer(k),"-months"),a$title),
            sha %in% c("91f47f21444d83913558dd7f6a637820af4b2ee158a1a5ecaddaca694500c174","3dcfc60d5cab926bcde31f7b424653bc40ebcea8603c1ac4484abfe535f32d31"))
  data.table(file=basename(f),version=a$version,title=a$title,source=a$summary,sha256=sha)
}))
fwrite(meta,file.path(dest,"netcdf.csv"))
# Import only the four unchanged helpers. No top-level writes or national processing.
for (e in parse("code/02_exposure/09_antecedent-drought.R")) {
  if (is.call(e) && identical(e[[1]],as.name("<-")) &&
      as.character(e[[2]])[1] %in% c("load_spei","month_before","hav","cells_near")) eval(e)
}
EARTH_KM <- 6371.0088
RADII <- 100
r6 <- rast(file.path(spei_dir,"spei06.nc"))
r12 <- rast(file.path(spei_dir,"spei12.nc"))
stopifnot(compareGeom(r6,r12),identical(time(r6),time(r12)),all(res(r6)==.5))
xy <- xyFromCell(r6,seq_len(ncell(r6)))
cell_lon <- xy[,1]; cell_lat <- xy[,2]
S6 <- load_spei("06")
S12 <- load_spei("12")
months <- format(seq(as.Date("2007-01-01"),as.Date("2023-12-01"),by="month"),"%Y-%m")
stopifnot(identical(S6$ym,months),identical(S12$ym,months))
valid <- !is.na(S6$m[,1])
M <- read_input("models-stage1")
L <- M$local_data[obs(M$local)]
stopifnot(nrow(L)==13063,!anyDuplicated(L$event_ID))
D <- read_input("analysis-sample")
pts <- D[(in_core | in_sens) & precision=="Local" & !bad_coordinate,
         .(x=list(lon),y=list(lat),day=date[1]),by=event_ID]
P <- pts[match(L$event_ID,event_ID)]
E <- read_input("antecedent-drought-events")[match(L$event_ID,event_ID)]
stopifnot(all(P$day==L$date),all(E$event_ID==P$event_ID),all(L$spei6==E$spei06_100))
month_index <- function(day) match(format(as.Date(day),"%Y-%m"),months)
end12 <- month_index(P$day)-1L
from6 <- month_index(P$day-365L)
to6 <- month_index(P$day-31L)
stopifnot(all(months[end12]==E$ym_before),min(end12)>=12L,min(from6)>0L,all(to6<=end12))
# Complete, equally weighted months including those containing the two endpoints.
measure <- function(i) {
  cell <- cells_near(P$y[[i]],P$x[[i]])[[1]]
  wt <- cos(cell_lat[cell]*pi/180)
  j <- end12[i]
  monthly <- function(m,idx) vapply(idx,function(u) weighted.mean(m[cell,u],wt,na.rm=TRUE),0.0)
  a <- monthly(S12$m,(j-11L):j)
  b <- monthly(S6$m,from6[i]:to6[i])
  c(length(cell),mean(a),mean(b))
}
z <- t(vapply(seq_len(nrow(L)),measure,numeric(3)))
X <- data.table(event_ID=L$event_ID,cells=z[,1],start12=months[end12-11L],end12=months[end12],
                start6=months[from6],end6=months[to6],months6=to6-from6+1L,
                main=L$spei6,mean12=z[,2],mean6=z[,3])
stopifnot(all(is.finite(z)),all(X$cells>0),all((X$main<=-1)==L$drought6))
fwrite(X[, .N,by=months6][order(months6)],file.path(dest,"month-counts.csv"))
fwrite(X,file.path(dest,"windows.csv"))
cat("Events",nrow(X),"from",min(X$start6),"to",max(X$end6),"\n")
