# Analysis summaries and data dictionary

## Supplementary summaries

- latitude.csv gives the local point count, median, 10th percentile and fraction below 0.8 for the cosine of latitude.
- exposure.csv gives percentages with at least one indicated exposure by radius (km). The suffix after same or diff gives the maximum lag in days.
- drought.csv gives the input count, non-missing count and percentage with SPEI-6 ≤ −1 by hazard.
- full-models.csv gives fitted sample sizes, exponentiated coefficients, lower and upper 95% limits and pseudo-R² (within R² for logOLS).
- proxies.csv gives observed counts and the 2nd, 50th and 98th percentiles in the units above. correlations.csv gives pairwise Pearson correlations in the same variable order.

## Restricted analysis tables

The files described below are generated locally by the [restricted workflow](../../docs/restricted-inputs.md) in `$OUT_DIR/analysis/`. The public archive contains only the summaries listed above. The separate education export contains `event_ID`, `edu_index` and `edu_msch`.


The May 2024 extract covers 2008–2023. Empty cells indicate unavailable or inapplicable values, never an assumed zero. Geographic coordinates describe places named in disaster reports. A national or regional point does not identify a local exposure. Local population totals use the union of 100 km geodesic footprints. For multi-location disasters, age shares use summed location counts for 2,034 disasters and a separate 5 arc-minute union extraction for 402. See the [spatial summaries](../../docs/restricted-inputs.md#s4-spatial-summaries). National counts use the whole country. Bands on episode rows refer to national counts.

Join events and locations on `event_ID`. The location table retains all points, including the first point on the event row. Join the first member of each national episode on `first_event_ID`. An episode chains consecutive starts no more than 30 days apart within country and type. Use national_input to select the 1,875 eligible records. Eleven additional Countrywide rows have a foreign name. The 13,488 local events include two without usable population. Of 13,486 model inputs, 9 lack a regressor and 414 are singleton observations. The estimation sample contains 13,063 events.

| File | Rows | Grain |
|---|---:|---|
| events.csv | 15,822 | One in-scope focal disaster, including 12,762 verified provider links |
| locations.csv | 20,304 | One retained location per record and fid |
| national-episodes.csv | 1,447 | One episode formed from 1,875 national records |

## Fields

| Field | Definition |
|---|---|
| `event_ID` | Unique study record key in events, repeated for locations. Use this for joins. |
| `Country` | Country name used in estimation. |
| `Year` | Reporting year. |
| `region` | Study world region. |
| `date` | Start date used in the study (ISO calendar date). First start for an episode. |
| `hazard` | Harmonised hazard family. |
| `subtype` | Original hazard subtype. |
| `precision` | Study location class (Local, Regional, Countrywide or Mixed). |
| `displacement` | Reported internal displacements, summed across episode members where applicable. Counts movements. |
| `n_locations` | Retained location rows for this record. |
| `first_lon` | Longitude (WGS84 decimal degrees). |
| `first_lat` | Latitude (WGS84 decimal degrees). |
| `first_fid` | Location key for the first retained row used for place assignment. |
| `idmc_event_id` | Provider identifier only for verified matches. Multiple records can share an ID. |
| `record_match_status` | Crosswalk result (verified, unmatched, ambiguous or inferred_revision_candidate). |
| `idmc_raw_date_accuracy` | Source date audit label, independent of provider ID verification, Day, Week, Month or Year. A blank indicates unknown precision. Use `record_match_status` to distinguish verified links from other matches. |
| `rec_same_365_100` | Local count of preceding (31–365 days) disasters of the same hazard type. |
| `rec_diff_365_100` | Local count of preceding (31–365 days) disasters of a different hazard type. |
| `conc_same_30_100` | Local count of concurrent (±30 days) disasters of the same hazard type. |
| `conc_diff_30_100` | Local count of concurrent (±30 days) disasters of a different hazard type. |
| `rec_same` | Band (0, 1, 2-4 or 5+) for preceding (31–365 days) disasters of the same hazard type. |
| `rec_diff` | Band (0, 1, 2-4 or 5+) for preceding (31–365 days) disasters of a different hazard type. |
| `conc_same` | Band (0, 1, 2-4 or 5+) for concurrent (±30 days) disasters of the same hazard type. |
| `conc_diff` | Band (0, 1, 2-4 or 5+) for concurrent (±30 days) disasters of a different hazard type. |
| `pop` | Exposed population, persons. |
| `log_pop` | Natural logarithm of exposed population. |
| `young` | Population under 15 (%). |
| `old` | Population aged 65 or over (%). |
| `rdi` | Relative deprivation (GRDI, 0–100). |
| `urban` | Urban footprint area (%). |
| `rural` | Rural footprint area (%). |
| `water` | Water footprint area (%). |
| `hc_logmin` | Population-weighted mean of ln(1 + motorised travel minutes). |
| `hc_share60` | Population beyond 60 minutes (%). |
| `edu_cov` | Population coverage of the education measure (%). |
| `lr_density` | ln(1 + long-run count within 100 km). |
| `spei6` | Mean SPEI-6 in the preceding month (standardised units). |
| `drought6` | 1 if preceding-month SPEI-6 ≤ −1, else 0. |
| `drought3` | 1 if preceding-month SPEI-3 ≤ −1, else 0. |
| `drought12` | 1 if preceding-month SPEI-12 ≤ −1, else 0. |
| `nat_conc_same` | National count of concurrent (±30 days) disasters of the same hazard type. |
| `nat_conc_diff` | National count of concurrent (±30 days) disasters of a different hazard type. |
| `nat_rec_same_365` | National count of preceding (31–365 days) disasters of the same hazard type. |
| `nat_rec_diff_365` | National count of preceding (31–365 days) disasters of a different hazard type. |
| `log_gdp` | Natural log of GDP per capita, PPP at constant 2017 international dollars. |
| `gov_eff` | Government effectiveness percentile rank (0–100). |
| `drought6_share` | Fraction of national territory in drought (0–1). |
| `local_input` | Included in local model input before missing values and singletons are removed. |
| `local_fit` | Used by the primary local PPML fit. |
| `national_input` | Included in the countrywide record sample. |
| `fid` | Location key, including generated keys for river replacements. |
| `row_id` | Row order after correction. |
| `lon` | Longitude (WGS84 decimal degrees). |
| `lat` | Latitude (WGS84 decimal degrees). |
| `allocated` | Allocated displacements on this row. Use events for full totals. |
| `first_event_ID` | First study record of the episode. |
| `episode_id` | Country, hazard and sequence key. |
| `n_records` | Countrywide records in this episode. |
| `World.Region` | Study world region. |
| `date_last` | Last component start date (ISO). |
| `epoch` | Nearest population epoch (2010, 2015 or 2020). |
| `iso3` | Country code used for covariates. |
| `national_fit` | Episode used by national PPML. |
| `edu_index` | Population-weighted education index for the preceding year (0–1). |
| `edu_msch` | Mean years of schooling for the preceding year. |
