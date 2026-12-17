#!/usr/bin/env bash
# Run from any directory. Relative configuration paths resolve from the repository root.
set -euo pipefail
cd "$(dirname "$0")/.."
export DATA_DIR="${DATA_DIR:-$PWD/restricted}"
export OUT_DIR="${OUT_DIR:-$PWD/build}"
export FIG_DIR="${FIG_DIR:-$PWD/figures}"
export FIG_WIDTH_MM=148 LANG=en_GB.UTF-8 LC_ALL=en_GB.UTF-8
export PYTHONDONTWRITEBYTECODE=1
plot() {
  mkdir -p "$FIG_DIR"
  for f in code/05_figures/[0-9]*.R; do
    echo "Drawing with $f"
    Rscript "$f"
  done
}
case "${1:---figures-only}" in
  --figures-only) plot; exit 0 ;;
  --models)
    for table in events national-episodes; do
      if [[ ! -r "$OUT_DIR/analysis/$table.csv" ]]; then
        echo "Model refitting needs restricted exports. See docs/restricted-inputs.md. Use --figures-only to redraw the figures." >&2
        exit 2
      fi
    done
    exec Rscript code/03_models/04_public-models.R ;;
  --full) ;;
  *) echo "Usage: $0 [--figures-only|--models|--full]" >&2; exit 2 ;;
esac

# Full replication starts from approved coordinates, extracted covariates and SPEI inputs.
# The historical audit and raster producers can be inspected separately.
if [[ ! -d "$DATA_DIR" ]]; then
  echo "Full analysis needs a separately obtained input bundle. See docs/restricted-inputs.md." >&2
  exit 2
fi
if [[ ! "${FIG1_FOCAL_ID:-}" =~ ^[0-9]+$ ]]; then
  echo "The full workflow needs FIG1_FOCAL_ID. See docs/restricted-inputs.md." >&2
  exit 2
fi
DATA_DIR="$(cd "$DATA_DIR" && pwd -P)"
src="$DATA_DIR/outputs/analysis-sample"
export SPEI_DIR="$DATA_DIR/inputs/slow-onsets/droughts/speibase-v2.10"
export CE="$DATA_DIR/audit/stage1-candidate-errors-v2.csv"
export MV="$DATA_DIR/audit/regression-audit.csv"
export R7="$DATA_DIR/audit/stage1-seven-region-points.csv"
export DATE_ACC="$DATA_DIR/audit/date-proposals.csv"
for f in "$src"/{final-locations,cloud-covariates,education-weights}.csv.gz \
         "$src"/{final-records,geocode-third-pass-approved,gdl-index,gdl-education-panel}.csv \
         "$src"/antecedent-drought-{events,national,records}.rds \
         "$DATA_DIR"/outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg \
         "$DATA_DIR"/outputs/events-buffers-geodesic/events-buffers-geodesic.csv.gz \
         "$DATA_DIR"/outputs/events-union-buffers/events-union-buffers.csv.gz \
         "$DATA_DIR"/outputs/internal-displacements/country_level_indicators.csv \
         "$DATA_DIR"/audit/{idmc-match,split-location-fragments}.csv \
         "$SPEI_DIR"/spei{06,12}.nc "$CE" "$MV" "$R7" "$DATE_ACC"; do
  if [[ ! -r "$f" ]]; then echo "Missing restricted input $f" >&2; exit 2; fi
done
python3 -c 'import sys, numpy, pandas; assert sys.version_info >= (3,11)'
mkdir -p "$OUT_DIR"
OUT_DIR="$(cd "$OUT_DIR" && pwd -P)"
if [[ -n "$(ls -A "$OUT_DIR")" ]]; then echo "Use an empty OUT_DIR" >&2; exit 2; fi
export RES="$OUT_DIR/coauthor/task-c"
mkdir -p "$RES" "$OUT_DIR/coauthor/task-d"
for name in final-locations cloud-covariates education-weights; do
  gzip -dc "$src/$name.csv.gz" > "$OUT_DIR/$name.csv"
done
cp "$src"/{final-records,geocode-third-pass-approved,gdl-index,gdl-education-panel}.csv "$OUT_DIR/"
cp "$DATA_DIR/audit/split-location-fragments.csv" "$OUT_DIR/"
# Optional historical validation requires previously adjudicated blinded reviews.
if [[ -d "$DATA_DIR/audit/validation" ]]; then
  review="$OUT_DIR/data/geocoding/audit2-2026-10-31"
  mkdir -p "$review"/{inputs,shards}
  cp "$DATA_DIR/audit/validation/random-sample-frame.csv" "$review/inputs/"
  cp "$DATA_DIR/audit/validation"/{review-a,review-b,adjudication}.csv "$review/shards/"
  python3 code/01_sample/12_stress-test-sample.py
  python3 code/01_sample/13_review-statistics.py
fi
unset SINGLE_ONLY SENS_HAZ RADIUS SCOPE_GEO SCOPE SAMPLE
for f in code/01_sample/{15,16}_*.R code/02_exposure/0{3,6,7,8}_*.R; do Rscript "$f"; done
# Reuse frozen spatial extractions. The optional independent extraction needs SPEI-3 as well.
if [[ "${REEXTRACT_DROUGHT:-0}" == 1 ]]; then
  Rscript code/02_exposure/09_antecedent-drought.R
else
  cp "$src"/antecedent-drought-{events,national,records}.rds "$OUT_DIR/"
fi
for radius in 100 50 200; do RADIUS="$radius" Rscript code/03_models/01_models.R; done
SENS_HAZ="Wave action" Rscript code/03_models/01_models.R
Rscript code/03_models/02_key-estimates.R
Rscript code/03_models/03_export-analysis.R
bash code/03_models/05_temperature-sensitivity.sh
a=code/04_analyses
for f in "$a"/0[1-6]_*.R; do Rscript "$f"; done
for part in variants loco monitor; do PART="$part" Rscript "$a"/07_*.R; done
for f in "$a"/09_*.R "$a"/1[0-6]_*.R; do Rscript "$f"; done
# 18 launches worker 17. The convergence-adjusted tables go into a separate folder.
python3 "$a"/18_*.py
python3 "$a"/19_*.py
Rscript "$a"/08_*.R
# Collect the two accepted S3 fits separately from the S13 omissions.
awk 'NR == 1 || FNR > 1' "$OUT_DIR/mislocation-refit.csv" "$OUT_DIR/region-point-refit.csv" > "$OUT_DIR/convergence/location-refits.csv"
for f in "$a"/2[0-7]_*.R; do Rscript "$f"; done
plot
