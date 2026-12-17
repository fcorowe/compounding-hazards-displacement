suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
fig_dir <- Sys.getenv("FIG_DIR", "figures")
source("code/05_figures/fig-style.R")
if (fam != "IBM Plex Sans") stop("IBM Plex Sans is required. See README.md.")
read_figure <- function(figure, table) {
  fread(file.path("data/figure-data", figure, paste0(table, ".csv")), sep = ",", encoding = "UTF-8")
}
