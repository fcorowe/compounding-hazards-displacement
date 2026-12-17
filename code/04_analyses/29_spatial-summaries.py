"""Recompute S4 summaries using final points and the historical paired extracts.

Run from the repository root with DATA_DIR pointing to the study input bundle.
Only aggregate results are written. WorldPop grids use geographic cell centres.
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(os.getenv("DATA_DIR", "restricted"))
OUTPUTS = ROOT / "outputs"
RECORDS = Path(os.getenv("OUT_DIR", "build")) / "analysis"
RADIUS = 100
EARTH_KM = 6371.0088
EPOCHS = [2010, 2015, 2020]


def footprint(grid, lat, lon):
    """Return global pixel numbers and population for a single circular footprint."""
    t = grid.transform
    if not (grid.crs.to_epsg() == 4326 and t.b == t.d == 0 and t.a > 0 > t.e):
        raise ValueError("Expected a north-up WGS84 population grid")
    # Bound the search window conservatively, then apply the study distance test.
    span = np.degrees(RADIUS / EARTH_KM) + 0.02
    width = span / np.cos(np.radians(min(89.99, abs(lat) + span)))
    row, col = grid.index(lon, lat)
    nr, nc = int(np.ceil(span / -t.e)) + 1, int(np.ceil(width / t.a)) + 1
    y0, y1 = max(row - nr, 0), min(row + nr + 1, grid.height)
    cols = np.arange(col - nc, col + nc + 1) % grid.width
    rows = np.arange(y0, y1)
    a = np.radians(t.f + (rows + .5) * t.e).astype(np.float32)[:, None]
    b = np.radians(t.c + (cols + .5) * t.a).astype(np.float32)[None, :]
    p, q = np.radians([lat, lon]).astype(np.float32)
    h = np.sin((a-p)/2)**2 + np.cos(p)*np.cos(a)*np.sin((b-q)/2)**2
    inside = 2 * EARTH_KM * np.arcsin(np.sqrt(np.clip(h, 0, 1))) <= RADIUS
    # Read the two sides separately if a window crosses the antimeridian.
    parts = np.split(cols, np.flatnonzero(np.diff(cols) != 1) + 1)
    values = np.concatenate([grid.read(1, window=((y0, y1), (c[0], c[-1]+1)))
                             for c in parts], axis=1)[inside].astype(float)
    values[(values < 0) | ~np.isfinite(values)] = 0
    i, j = np.nonzero(inside)
    return rows[i] * grid.width + cols[j], values


def overlap(events, points, open_grid):
    result = []
    groups = points.groupby("event_ID")
    for year, subset in events.groupby("epoch"):
        path = ROOT / "inputs/worldpop/population" / f"ppp_{year}_1km_Aggregated.tif"
        with open_grid(path) as grid:
            for event in subset.sort_values("first_lat").itertuples():
                cells, populations = [], []
                for pt in groups.get_group(event.event_ID).itertuples():
                    ids, values = footprint(grid, pt.lat, pt.lon)
                    cells.append(ids)
                    populations.append(values)
                totals = [v.sum() for v in populations]
                keep = np.unique(np.concatenate(cells), return_index=True)[1]
                union = np.concatenate(populations)[keep].sum()
                if not (len(cells) == event.n_locations and 0 < union
                        and max(totals) <= union + 1e-6 and union <= sum(totals) + 1e-6
                        and abs(union - event.pop) < 1e-6):
                    raise ValueError(f"Check footprint and population for event {event.event_ID}")
                result.append(union / sum(totals))
    return np.array(result)


def age_methods(events, points, geo):
    cc = pd.read_csv(OUTPUTS / "analysis-sample/cloud-covariates.csv.gz",
                     usecols=["unit_id", "pop_100", "per_young_100", "per_old_100"])
    updated = cc.dropna(subset=["pop_100"]).set_index("unit_id")
    keys = "e" + events.event_ID.astype(str)
    mask = keys.isin(updated.index)
    expected = updated.reindex(keys)[["per_young_100", "per_old_100"]].to_numpy()
    rows = points.merge(events.loc[~mask, ["event_ID", "epoch"]], on="event_ID")
    joined = rows.merge(geo, on=["event_ID", "fid"], validate="one_to_one", how="left")
    for field in ["pop", "pop_young", "pop_old"]:
        joined[field] = np.select([joined.epoch == year for year in EPOCHS],
                                  [joined[f"{field}_{year}_100"] for year in EPOCHS])
    counts = joined.groupby("event_ID")[["pop", "pop_young", "pop_old"]].sum()
    ratios = 100 * counts[["pop_young", "pop_old"]].div(counts["pop"], axis=0)
    expected[~mask] = ratios.loc[events.loc[~mask, "event_ID"]].to_numpy()
    np.testing.assert_allclose(expected, events[["young", "old"]].values, atol=1e-7, rtol=0)
    return int((~mask).sum()), int(mask.sum())


def benchmark(geo):
    planar = pd.read_csv(OUTPUTS / "events-buffers-combined/events-buffers-combined.csv",
                         usecols=["event_ID", "Location", "pop_2020_100", "rdi_100"])
    # These historical exports share the same source order (one row per fid).
    np.testing.assert_array_equal(geo.fid, np.arange(1, len(geo)+1))
    np.testing.assert_array_equal(geo.event_ID, planar.event_ID)
    np.testing.assert_array_equal(geo.Location.fillna(""), planar.Location.fillna(""))
    ratio = geo.pop_2020_100 / planar.pop_2020_100
    finite = np.isfinite(ratio)
    lat = geo.lat.abs()
    bands = [0, 15, 30, 40, 50, 60, 90]
    records = []
    for lower, upper in zip(bands, bands[1:]):
        subset = ratio[finite & (lat >= lower) & (lat < upper)]
        records.append((lower, upper, len(subset), subset.median()))
    if sum(row[2] for row in records) != finite.sum():
        raise ValueError("Unassigned historical population ratios")
    paired = np.isfinite(geo.rdi_100) & np.isfinite(planar.rdi_100)
    corr = geo.rdi_100[paired].corr(planar.rdi_100[paired])
    return records, len(geo), int(finite.sum()), int(paired.sum()), corr


def main(open_grid):
    fields = ["fid", "event_ID", "Location", "lat", "rdi_100"]
    fields += [f"{col}_{yr}_100" for col in ["pop", "pop_young", "pop_old"] for yr in EPOCHS]
    geo = pd.read_csv(OUTPUTS / "events-buffers-geodesic/events-buffers-geodesic.csv.gz",
                      usecols=fields, keep_default_na=False, na_values=["", "NA"])
    bands, aligned, finite, paired, corr = benchmark(geo)
    events = pd.read_csv(RECORDS / "events.csv", float_precision="round_trip")
    events = events[(events.precision == "Local") & (events.n_locations > 1)].copy()
    events["epoch"] = np.select([events.Year <= 2012, events.Year <= 2017], EPOCHS[:2], 2020)
    points = pd.read_csv(RECORDS / "locations.csv", float_precision="round_trip")
    points = points[points.event_ID.isin(events.event_ID)]
    individual, union = age_methods(events, points, geo)
    ratios = overlap(events, points, open_grid)
    summary = dict(radius_km=RADIUS, disasters=len(events), location_rows=len(points),
                   median_union_to_sum=np.median(ratios),
                   median_overstatement_pct=np.median(100 * (1 / ratios - 1)),
                   age_location_sums=individual, age_union_5arcmin=union)
    target = Path(os.getenv("S4_DIR", "results/tables"))
    target.mkdir(exist_ok=True, parents=True)
    pd.DataFrame([summary]).to_csv(target / "multi-location-overlap.csv", index=False, float_format="%.10g")
    pd.DataFrame(bands, columns=["abs_lat_from", "abs_lat_to", "valid_ratios", "median_ratio"]).to_csv(
        target / "latitude-bands.csv", index=False, float_format="%.10g")
    pd.DataFrame([dict(radius_km=RADIUS, epoch=2020, aligned_rows=aligned,
                       valid_ratios=finite, paired_grdi=paired, grdi_correlation=corr)]).to_csv(
        target / "buffer-comparison.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    import rasterio
    main(rasterio.open)
