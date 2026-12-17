# Preserve row order and the precision of numeric plotting inputs.
put <- function(figure, name, rows) {
  folder <- file.path("data/figure-data", figure)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  fwrite(rows, file.path(folder, paste0(name, ".csv")))
}
