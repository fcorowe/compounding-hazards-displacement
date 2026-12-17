# Rebuilding the study from approved inputs

The [runner](../code/run-all.sh) starts at the approved geocoding decisions and saved raster extractions. These files require separate access. The public inputs reproduce all figures. Refitting the four principal models requires restricted records. Do not point the runner at a live working analysis. Use a read-only copy of the inputs and an empty output directory in a disposable checkout.

## Running the analysis

Prepare the bundle below in `restricted/`. Set `FIG1_FOCAL_ID` to the study identifier for the focal flood used in Figure 1c, as supplied with the study records. The public drawing command uses the rendered symbol layer and needs no identifier. Script 01 in stage 04 regenerates this layer from the restricted input bundle.

```sh
bash code/run-all.sh --full
```

Use a new, empty `OUT_DIR` for each full run. The defaults are `DATA_DIR=restricted`, `OUT_DIR=build` and `FIG_DIR=figures`. The full workflow writes event, location, national episode and education tables to `$OUT_DIR/analysis/`. Keep that directory private. The [dictionary](../data/analysis/README.md) describes the columns.

After stage 03 produces these restricted exports, run the following commands from the repository root with the same `OUT_DIR`. The first prints the 52 principal estimates as CSV. The second prints the descriptive statistics.

```sh
bash code/run-all.sh --models
Rscript code/04_analyses/28_descriptive-statistics.R
```

## Input layout

Place the following beneath `DATA_DIR`. Keep the original study keys and file formats.

The location sensitivity scripts read `source_stage1_fid` and `correction_status` from `audit/stage1-candidate-errors-v2.csv`. If the status column has a different name, set `CORRECTION_STATUS_COLUMN` to its exact header before running the workflow. The scripts read the source file without modifying it.

The temperature sensitivity script sets `SCOPE=without_temperature`. For a separate run of the sample construction script, `SCOPE_GEO=before_third_pass` skips the third pass of geocoding corrections. The full workflow uses the approved coordinates.

```text
outputs/
  analysis-sample/
    final-locations.csv.gz
    final-records.csv
    geocode-third-pass-approved.csv
    cloud-covariates.csv.gz
    education-weights.csv.gz
    gdl-index.csv
    gdl-education-panel.csv
    antecedent-drought-events.rds
    antecedent-drought-national.rds
    antecedent-drought-records.rds
  event-locations/unique-locations/unique-locations-all-divided.gpkg
  events-buffers-geodesic/events-buffers-geodesic.csv.gz
  events-union-buffers/events-union-buffers.csv.gz
  internal-displacements/country_level_indicators.csv
audit/
  idmc-match.csv
  date-proposals.csv
  split-location-fragments.csv
  stage1-candidate-errors-v2.csv
  regression-audit.csv
  stage1-seven-region-points.csv
inputs/slow-onsets/droughts/speibase-v2.10/
  spei06.nc
  spei12.nc
```

The audit files contain the identifier crosswalk, original date labels, split names and location sensitivity decisions. The third pass records 588 approved location decisions. The geodesic and union tables supply point and event footprints. The country indicators and GDL panel provide national controls and lagged education. Keep the cached drought tables for the principal models. To recompute those tables also provide spei03.nc and set `REEXTRACT_DROUGHT=1`. S14 always reads the two longer grids.

If the original blinded reviews are available, add `audit/validation/` with random-sample-frame.csv, review-a.csv, review-b.csv and adjudication.csv. This enables the separate S3 sampling and agreement calculations. The earlier geocoding scripts document parsing, provider lookups and reviewed decisions. Do not replay live geocoding as a substitute for the historical coordinates. Scripts 01–05 in the exposure stage document spatial extraction, with 03 run to identify changed units. Original rasters, model objects and person-level review notes are excluded.

## S3 location sensitivity models

Scripts 15 and 16 use [the same refit procedure](../code/04_analyses/location-refits.R) for two within-place PPML specifications. E2 uses replacement coordinates for 85 confirmed points and excludes 74 without replacements. G3 also moves seven Philippine points to their named regions. For E2 the reference is E0, and for G3 it is G0.

The initial fit uses up to 200 iterations. For these two specifications the scripts retain the initial estimation rows in order and refit from the reference model’s linear predictor with up to 1,000 iterations. An unseen fixed-effect level starts at zero. Each refit must converge, and its maximum normalised residuals for fixed effects and regressors must each be no greater than ten times the corresponding reference maximum. A failed check stops the script before it writes the estimates.

The accepted coefficients, standard errors, P values, ratios and confidence limits appear in the B1 PPML rows of [the mislocation table](../results/tables/mislocation-sensitivity.csv) and [the regional point table](../results/tables/region-point-sensitivity.csv). The runner collects both fits in [the location refit table](../results/tables/convergence/location-refits.csv). These models are separate from the S13 omission analyses.

## S4 spatial summaries

The [S4 script](../code/04_analyses/29_spatial-summaries.py) runs separately from the full workflow. It uses the restricted event and location tables under `$OUT_DIR/analysis/`, the geodesic and cloud extracts listed above and four additional files under `DATA_DIR`.

```text
inputs/worldpop/population/
  ppp_2010_1km_Aggregated.tif
  ppp_2015_1km_Aggregated.tif
  ppp_2020_1km_Aggregated.tif
outputs/events-buffers-combined/events-buffers-combined.csv
```

Run from the repository root with NumPy, pandas and Rasterio installed. The study run used versions 2.0.2, 2.3.3 and 1.4.3 respectively.

```sh
DATA_DIR=restricted S4_DIR=build/s4 python3 code/04_analyses/29_spatial-summaries.py
```

The script writes three aggregate tables to `S4_DIR`, which defaults to `results/tables`. For [buffer comparison](../results/tables/buffer-comparison.csv) and [latitude bands](../results/tables/latitude-bands.csv), keep both historical point exports in their original order. The script checks row identifiers, event keys and place names before comparing the 100 km extracts. Population ratios divide the geodesic count by the planar count for 2020. Absolute latitude bands include their lower limit and exclude their upper limit. This benchmark uses the full paired exports. The [analysis latitude table](../data/analysis/latitude.csv) uses the final sample.

For [multi-location overlap](../results/tables/multi-location-overlap.csv), the script counts each population cell once in the union and checks the result against each local event total. It calculates the percentage overstatement for each event as 100 × (sum of point counts / union count − 1), then takes the median. It also checks the source of both age shares.

## Execution order

1. Stage 01 scripts 15–16 construct the corrected sample and national episodes. Stage 02 scripts 03 and 06–08 build unit lists, decay and lead windows.
2. Stage 03 fits the 100, 50 and 200 km and wave variants, writes the restricted analysis files and recomputes the reduced hazard sample from the approved points.
3. Stage 04 scripts 01–07 compute analyses and prepare plot inputs. Scripts 09–16 run deletion and geocoding sensitivities. Script 18 runs worker 17 and selects non-converged specifications for one warm refit each. Script 19 applies the convergence criteria and writes estimates and omission ranges. Script 08 then exports the figure inputs. Scripts 20–27 cover place effects, any preceding hazard, drought and supporting tables.
4. Stage 05 draws the figures. The Fig. 2 and 6 script serves both figures. Figure 4 and 5 scripts also draw related supplements. Figure S13 uses an exact copy of the accepted convergence table.

Model objects and newly estimated tables go to `OUT_DIR`. The frozen reference tables in `results/tables` stay fixed. The runner replaces summary and plotting CSVs under `data/analysis` and `data/figure-data` as well as output figures. The registers give the hashes of the distributed files. Keep the local education export and all correction records private. The optional historical script 14 reads a separate CSV of approved location identifiers (column `fid`) via `NINE_APPROVALS`. Its input reviews and output belong in private storage. The full runner starts with the approved geocodes and skips that script. Inspect convergence diagnostics before using new fits.
