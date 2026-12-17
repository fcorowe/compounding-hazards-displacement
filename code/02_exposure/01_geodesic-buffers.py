"""
01_geodesic-buffers.py — population, age, deprivation and degree-of-urbanisation
covariates within geodesic (true ground-distance) buffers around event locations.

Replaces the EPSG:3857 buffers of scripts 02/03/05/06/07. A raster cell is
inside an r-km buffer when the great-circle distance from the event location to the
cell centre is <= r km (sphere, R = 6371.0088 km). This is equivalent to a circle of
radius r in an azimuthal equidistant projection centred on each event.

Summaries per radius (50-300 km), matching the existing column conventions:
  pop_{yr}_{r}, pop_young_{yr}_{r}, pop_old_{yr}_{r}  : sums of WorldPop counts
  rdi_{r}                                              : cell-area-weighted mean GRDI v1
  rdi_valid_{r}                                        : share (%) of buffer area with GRDI data
  {smod class}_{yr}_{r}                                : % of buffer land+water area by SMOD class
Cell areas on a regular lon/lat grid scale with cos(latitude); area weights use this.

Usage: python3 01_geodesic-buffers.py DATA_DIR OUT_DIR [N_POINTS_FOR_TEST]
Requires numpy, pandas, rasterio. Reads coordinates from the mapping GeoPackage.
"""
import os, sys, time, sqlite3, struct
import numpy as np, pandas as pd, rasterio
from rasterio.windows import Window
from multiprocessing import Pool

RADII = np.array([50, 100, 150, 200, 250, 300], dtype=float)
RMAX, EARTH_KM, STEP = RADII.max(), 6371.0088, 50.0
BAND = 18.0   # latitude band (degrees) read per raster pass (wide bands minimise re-reading margins)
MAXPTS = 2000  # split denser bands so each task stays short
SMOD = {30: 'urban_centre', 23: 'urban_dense', 22: 'urban_semi_dense', 21: 'suburban',
        13: 'rural_cluster', 12: 'rural_low', 11: 'rural_vlow', 10: 'water'}
SMOD_NAMES = list(SMOD.values()) + ['nodata']
DATA = sys.argv[1]; OUT = sys.argv[2]; NTEST = int(sys.argv[3]) if len(sys.argv) > 3 else 0
CORR = os.environ.get('CORR')   # optional geocode-corrections.csv: compute corrected rows only
IN = os.path.join(DATA, 'inputs')

EPOCHS = (2010, 2015, 2020)   # nearest epoch to 2008-2023 events; 2005 not needed

def layers():
    L = []
    for yr in EPOCHS:
        L.append(('sum', f'pop_{yr}', f'{IN}/worldpop/population/ppp_{yr}_1km_Aggregated.tif'))
        L.append(('sum', f'pop_young_{yr}', f'{IN}/worldpop/young/young_total_{yr}.tif'))
        L.append(('sum', f'pop_old_{yr}', f'{IN}/worldpop/old/old_total_{yr}.tif'))
        L.append(('smod', f'smod_{yr}', f'{IN}/ghs-degree-of-urbanisation/GHS_SMOD_E{yr}_GLOBE_R2023A_4326_30ss_V2_0/GHS_SMOD_E{yr}_GLOBE_R2023A_4326_30ss_V2_0.tif'))
    L.append(('mean', 'rdi', f'{IN}/povmap-grdi-v1-grdiv1-geotiff/povmap-grdi-v1.tif'))
    return L

def read_points():
    gp = os.path.join(DATA, 'outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg')
    con = sqlite3.connect(gp)
    df = pd.read_sql('select fid, geom, event_ID, Location from "unique-locations-all-divided-new"', con)
    def xy(b):
        b = bytes(b); env = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[(b[3] >> 1) & 7]; o = 8 + env
        bo = '<' if b[o] == 1 else '>'; return struct.unpack(bo + 'dd', b[o + 5:o + 21])
    df[['lon', 'lat']] = np.array([xy(g) for g in df.geom]); df = df.drop(columns='geom')
    if CORR:   # corrected coordinates: recompute only the corrected rows
        c = pd.read_csv(CORR); c = c[c.status == 'corrected'][['fid', 'lat_new', 'lon_new']]
        df = df.merge(c, on='fid', how='inner'); df['lon'], df['lat'] = df.lon_new, df.lat_new
        df = df.drop(columns=['lat_new', 'lon_new'])
    u = df[['lon', 'lat']].round(6).drop_duplicates().reset_index(drop=True)
    if NTEST: u = u.sample(NTEST, random_state=7).reset_index(drop=True)
    return df, u

def bands_for(pts):
    """Latitude bands with at most MAXPTS points each (6-degree default, halved when dense)."""
    out = []
    def add(lo, hi):
        sel = np.where((pts[:, 1] >= lo) & (pts[:, 1] < hi))[0]
        if sel.size == 0: return
        if sel.size > MAXPTS and hi - lo > 0.75: mid = (lo + hi) / 2; add(lo, mid); add(mid, hi)
        else: out.append((lo, hi, sel))
    for b0 in np.arange(-90, 90, BAND): add(b0, b0 + BAND)
    return out

def task_file(name, lo): return os.path.join(OUT, 'parts', f'{name}__{lo:+08.3f}.npy')

def save_atomic(path, arr):
    tmp = path + '.tmp.npy'; np.save(tmp, arr); os.replace(tmp, path)


def prep(arr, kind, nod):
    if kind == 'smod':
        cls = np.full(arr.shape, len(SMOD_NAMES) - 1, np.int8)
        for k, code in enumerate(SMOD): cls[arr == code] = k
        return cls
    arr = arr.astype(np.float32, copy=False)
    bad = ~np.isfinite(arr) | (arr < -1e30)
    if nod is not None and np.isfinite(nod): bad |= (arr == nod)
    arr[bad] = 0.0 if kind == 'sum' else np.nan
    return arr

def summarise(kind, sub, d, la, nb):
    k = np.clip(np.ceil(d / STEP) - 1, 0, 6).astype(np.int64).ravel()
    w = np.broadcast_to(np.cos(la), d.shape).ravel()
    if kind == 'sum':
        return np.cumsum(np.bincount(k, weights=sub.ravel().astype(np.float64), minlength=7)[:6])[:, None]
    if kind == 'mean':
        v = sub.ravel(); ok = np.isfinite(v)
        num = np.cumsum(np.bincount(k[ok], weights=(w[ok] * v[ok]), minlength=7)[:6])
        den = np.cumsum(np.bincount(k[ok], weights=w[ok], minlength=7)[:6])
        tot = np.cumsum(np.bincount(k, weights=w, minlength=7)[:6])
        with np.errstate(invalid='ignore', divide='ignore'): return np.column_stack([num / den, 100 * den / tot])
    m = np.cumsum(np.bincount(k * nb + sub.ravel(), weights=w, minlength=7 * nb)[:6 * nb].reshape(6, nb), axis=0)
    with np.errstate(invalid='ignore', divide='ignore'): return 100 * m / m.sum(axis=1, keepdims=True)

def run_points_windowed(src, kind, sel, pts, res, nb, nod):
    T = src.transform; x0, dx, y0, dy = T.c, T.a, T.f, T.e; H, W = src.shape
    dl = RMAX / 111.19 + 0.02
    for q, i in enumerate(sel):
        lon, lat = pts[i]
        r0 = max(0, int(np.floor((y0 - (lat + dl)) / -dy))); r1 = min(H, int(np.ceil((y0 - (lat - dl)) / -dy)))
        if r1 <= r0:
            if kind == 'sum': res[q] = 0
            continue
        row_lat = y0 + dy * (np.arange(r0, r1) + 0.5)
        cmax = np.cos(np.radians(min(89.5, np.abs(row_lat).max())))
        half = min(W // 2, int(np.ceil((RMAX / (111.32 * max(cmax, 0.01)) + 0.02) / dx)))
        c = int(np.floor((lon - x0) / dx)); cols = np.arange(c - half, c + half + 1) % W
        if cols.min() == cols[0] and cols.max() == cols[-1]:   # no wrap
            sub = prep(src.read(1, window=Window(cols[0], r0, cols.size, r1 - r0)), kind, nod)
        else:
            sub = prep(src.read(1, window=Window(0, r0, W, r1 - r0)), kind, nod)[:, cols]
        la = np.radians(row_lat).astype(np.float32)[:, None]; lo_ = np.radians(x0 + dx * (cols + 0.5)).astype(np.float32)[None, :]
        p1, l1 = np.float32(np.radians(lat)), np.float32(np.radians(lon))
        h = np.sin((la - p1) / 2) ** 2 + (np.cos(p1) * np.cos(la)) * np.sin((lo_ - l1) / 2) ** 2
        d = (2 * EARTH_KM) * np.arcsin(np.sqrt(np.clip(h, 0, 1)))
        res[q] = summarise(kind, sub, d, la, nb)
    return res

def run_task(args):
    kind, name, path, lo, hi, sel, pts = args
    t0 = time.time()
    nb = len(SMOD_NAMES) if kind == 'smod' else 1
    res = np.full((sel.size, len(RADII), 2 if kind == 'mean' else nb), np.nan)
    with rasterio.open(path) as src:
        T = src.transform; x0, dx, y0, dy = T.c, T.a, T.f, T.e; H, W = src.shape; nod = src.nodata
        dlat_max = RMAX / 111.19 + 0.02
        r0 = max(0, int(np.floor((y0 - (hi + dlat_max)) / -dy)))
        r1 = min(H, int(np.ceil((y0 - (lo - dlat_max)) / -dy)))
        if r1 <= r0:
            if kind == 'sum': res[:] = 0
            save_atomic(task_file(name, lo), np.column_stack([sel, res.reshape(sel.size, -1)])); return name, lo, 0
        # tiled rasters with few points: read a window per point instead of the full-width band
        per_point = src.block_shapes[0][0] > 1 and sel.size <= int(os.environ.get('PERPOINT_MAX', 0))
        arr = None if per_point else src.read(1, window=Window(0, r0, W, r1 - r0))
        if per_point:
            res = run_points_windowed(src, kind, sel, pts, res, nb, nod)
            save_atomic(task_file(name, lo), np.column_stack([sel, res.reshape(sel.size, -1)]))
            return name, lo, time.time() - t0
        if kind == 'smod':
            cls = np.full(arr.shape, len(SMOD_NAMES) - 1, np.int8)
            for k, code in enumerate(SMOD): cls[arr == code] = k
            arr = cls
        else:
            arr = arr.astype(np.float32, copy=False)
            bad = ~np.isfinite(arr) | (arr < -1e30)
            if nod is not None and np.isfinite(nod): bad |= (arr == nod)
            arr[bad] = 0.0 if kind == 'sum' else np.nan; del bad
        row_lat = y0 + dy * (np.arange(r0, r1) + 0.5)
        for q, i in enumerate(sel):
            lon, lat = pts[i]
            rr = np.where(np.abs(row_lat - lat) <= dlat_max)[0]
            if rr.size == 0:
                if kind == 'sum': res[q] = 0
                continue
            cmax = np.cos(np.radians(min(89.5, np.abs(row_lat[rr]).max())))
            half = min(W // 2, int(np.ceil((RMAX / (111.32 * max(cmax, 0.01)) + 0.02) / dx)))
            c = int(np.floor((lon - x0) / dx))
            cols = np.arange(c - half, c + half + 1) % W
            sub = arr[np.ix_(rr, cols)]
            la = np.radians(row_lat[rr]).astype(np.float32)[:, None]
            lo_ = np.radians(x0 + dx * (cols + 0.5)).astype(np.float32)[None, :]
            p1, l1 = np.float32(np.radians(lat)), np.float32(np.radians(lon))
            h = np.sin((la - p1) / 2) ** 2 + (np.cos(p1) * np.cos(la)) * np.sin((lo_ - l1) / 2) ** 2
            d = (2 * EARTH_KM) * np.arcsin(np.sqrt(np.clip(h, 0, 1)))
            # radii are 50-km multiples: bin j holds 50j < d <= 50(j+1); bin 6 = beyond 300 km
            k = np.clip(np.ceil(d / STEP) - 1, 0, 6).astype(np.int64).ravel()
            w = np.broadcast_to(np.cos(la), d.shape).ravel()
            if kind == 'sum':
                res[q, :, 0] = np.cumsum(np.bincount(k, weights=sub.ravel().astype(np.float64), minlength=7)[:6])
            elif kind == 'mean':
                v = sub.ravel(); ok = np.isfinite(v)
                num = np.cumsum(np.bincount(k[ok], weights=(w[ok] * v[ok]), minlength=7)[:6])
                den = np.cumsum(np.bincount(k[ok], weights=w[ok], minlength=7)[:6])
                tot = np.cumsum(np.bincount(k, weights=w, minlength=7)[:6])
                with np.errstate(invalid='ignore', divide='ignore'):
                    res[q, :, 0] = num / den; res[q, :, 1] = 100 * den / tot
            else:
                m = np.cumsum(np.bincount(k * nb + sub.ravel(), weights=w, minlength=7 * nb)[:6 * nb].reshape(6, nb), axis=0)
                with np.errstate(invalid='ignore', divide='ignore'):
                    res[q] = 100 * m / m.sum(axis=1, keepdims=True)
    save_atomic(task_file(name, lo), np.column_stack([sel, res.reshape(sel.size, -1)]))
    return name, lo, time.time() - t0

def load_layer(kind, name, n):
    nb = len(SMOD_NAMES) if kind == 'smod' else 1; last = 2 if kind == 'mean' else nb
    res = np.full((n, len(RADII), last), np.nan); import glob
    for f in glob.glob(os.path.join(OUT, 'parts', f'{name}__*[0-9].npy')):
        a = np.load(f); res[a[:, 0].astype(int)] = a[:, 1:].reshape(-1, len(RADII), last)
    return res

if __name__ == '__main__':
    os.makedirs(os.path.join(OUT, 'parts'), exist_ok=True)
    budget = float(os.environ.get('BUDGET', 0))   # seconds; 0 = run to completion
    t_start = time.time()
    df, u = read_points(); pts = u[['lon', 'lat']].to_numpy()
    u.to_csv(os.path.join(OUT, 'points.csv'), index=False)
    if CORR:   # corrected rows: compute only the epoch matched to each row's event year
        yrs = pd.read_sql('select fid, "Year" yr from "unique-locations-all-divided-new"', sqlite3.connect(os.path.join(DATA, 'outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg')))
        dd = df.merge(yrs, on='fid'); dd['epoch'] = np.where(dd.yr <= 2012, 2010, np.where(dd.yr <= 2017, 2015, 2020))
        dd = dd.assign(lon=dd.lon.round(6), lat=dd.lat.round(6)).merge(u.reset_index(), on=['lon', 'lat'])
        need = {y: set(dd.loc[dd.epoch == y, 'index']) for y in EPOCHS}
        def keep(n, sel):
            y = n.split('_')[-1]
            return sel if not y.isdigit() else np.array([i for i in sel if i in need[int(y)]], dtype=int)
    else:
        keep = lambda n, sel: sel
    pending = [(k, n, p, lo, hi, keep(n, sel), pts) for k, n, p in layers() for lo, hi, sel in bands_for(pts)
               if not os.path.exists(task_file(n, lo)) and keep(n, sel).size]
    pending.sort(key=lambda t: -t[5].size)
    est = lambda t: float(os.environ.get('EST0', 40)) + float(os.environ.get('EST1', 0.02)) * t[5].size
    print(f'pending tasks: {len(pending)}', flush=True)
    with Pool(int(os.environ.get('NPROC', 4))) as pool:
        running = []
        while pending or running:
            for r in [r for r in running if r.ready()]:
                n_, lo_, dt_ = r.get(); print(f'  done {n_} band {lo_:+.1f}: {dt_:.0f}s', flush=True)
            running = [r for r in running if not r.ready()]
            while pending and len(running) < pool._processes:
                nxt = next((t for t in pending if not budget or time.time() - t_start + est(t) < budget), None)
                if nxt is None: pending = []; break
                pending.remove(nxt); running.append(pool.apply_async(run_task, (nxt,)))
            time.sleep(0.5)
    left = sum(1 for k, n, p in layers() for lo, hi, sel in bands_for(pts) if not os.path.exists(task_file(n, lo)) and keep(n, sel).size)
    print(f'remaining tasks: {left}; elapsed {time.time() - t_start:.0f}s', flush=True)
    if left: sys.exit(0)
    # assemble to the 21,824 event-location rows
    out = u.copy()
    for kind, name, _ in layers():
        a = load_layer(kind, name, len(u))
        for j, r in enumerate(RADII.astype(int)):
            if kind == 'sum': out[f'{name}_{r}'] = a[:, j, 0]
            elif kind == 'mean': out[f'rdi_{r}'] = a[:, j, 0]; out[f'rdi_valid_{r}'] = a[:, j, 1]
            else:
                yr = name.split('_')[1]
                for c, cn in enumerate(SMOD_NAMES): out[f'{cn}_{yr}_{r}'] = a[:, j, c]
    for yr in EPOCHS:
        for r in RADII.astype(int):
            with np.errstate(invalid='ignore', divide='ignore'):
                out[f'per_young_{yr}_{r}'] = 100 * out[f'pop_young_{yr}_{r}'] / out[f'pop_{yr}_{r}']
                out[f'per_old_{yr}_{r}'] = 100 * out[f'pop_old_{yr}_{r}'] / out[f'pop_{yr}_{r}']
    df = df.assign(lon=df.lon.round(6), lat=df.lat.round(6)).merge(out, on=['lon', 'lat'], how='left' if not (NTEST or CORR) else 'inner')
    df.sort_values('fid').to_csv(os.path.join(OUT, 'events-buffers-geodesic-corrections.csv' if CORR else 'events-buffers-geodesic.csv'), index=False)
    print('done', df.shape, flush=True)
