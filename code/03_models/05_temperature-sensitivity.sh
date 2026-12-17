#!/usr/bin/env bash
# Recompute the reduced hazard scope with the final locations. Reuse geographic
# extractions keyed by event or location, never an older pre-correction fit.
set -euo pipefail
sub="$OUT_DIR/without-temperature"
mkdir "$sub"
cp "$OUT_DIR"/{final-locations,final-records,geocode-third-pass-approved,cloud-covariates,education-weights,gdl-index,gdl-education-panel}.csv "$sub"
cp "$OUT_DIR"/antecedent-drought-{events,national}.rds "$sub"
export OUT_DIR="$sub" SCOPE=without_temperature
Rscript code/01_sample/15_analysis-sample.R
Rscript code/01_sample/16_national-episodes.R
Rscript code/03_models/01_models.R
