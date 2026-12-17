"""
02_event-union-buffers.py — event-level covariates over the UNION of an event's geodesic buffers,
computed at 50, 100 and 200 km and only for the population epoch matched to each event.
Age shares are not unioned here (see script 16: ratio estimate from record-level buffers).

For each multi-location Local event (weather-related scope), a 30-arc-second cell is inside the
event's r-km footprint when its centre lies within r km (great-circle) of ANY of the event's geocoded
locations. Population is therefore counted once where buffers overlap. Same layers, radii, column
conventions and epochs as 01_geodesic-buffers.py. Single-location events need no union: their
event-level covariates equal the record-level values in events-buffers-geodesic.

Usage: python3 02_event-union-buffers.py DATA_DIR OUT_DIR   (env BUDGET, NPROC as in script 13)
"""
import os, sys, time, glob, importlib.util
import numpy as np, pandas as pd, rasterio
from rasterio.windows import Window
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('g13', os.path.join(HERE, '01_geodesic-buffers.py'))
g = importlib.util.module_from_spec(spec); sys.argv = sys.argv[:3]; spec.loader.exec_module(g)
EARTH_KM, STEP, SMOD, SMOD_NAMES = g.EARTH_KM, g.STEP, g.SMOD, g.SMOD_NAMES
# Event-level models use 50, 100 (primary) and 200 km; union computed for these radii only.
RADII = np.array([50, 100, 200], dtype=float); RMAX = RADII.max(); NB_R = int(RMAX / STEP)
DATA, OUT = sys.argv[1], sys.argv[2]
CORE = ('Flood', 'Storm', 'Wildfire')

def read_events():
    import sqlite3
    df, _ = g.read_points()
    con = sqlite3.connect(os.path.join(DATA, 'outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg'))
    a = pd.read_sql('select fid, "Hazard.Type" ht, "Hazard.Sub.Type" hs, "Geolocation.Type" geotype, "Year" yr from "unique-locations-all-divided-new"', con)
    df = df.merge(a, on='fid')
    core = df.ht.isin(CORE) | ((df.ht == 'Mass Movement') & (df.hs == 'Landslide/Wet Mass Movement'))
    loc = df[core & (df.geotype == "Local") & (df.lon.abs() <= 180)]
    # drop locations geocoded outside the event's country (01_geocode-country-check.R; > 50 km)
    chk = pd.read_csv(os.path.join(DATA, 'outputs/analysis-sample/geocode-country-check.csv'))
    loc = loc[~loc.fid.isin(chk.loc[chk.outside_country, 'fid'])]
    n = loc.groupby('event_ID').fid.transform('size'); loc = loc[n > 1]
    ev = loc.groupby('event_ID').agg(lat_c=('lat', 'mean'), lat_min=('lat', 'min'), lat_max=('lat', 'max'), yr=('yr', 'first')).reset_index()
    ev['epoch'] = np.where(ev.yr <= 2012, 2010, np.where(ev.yr <= 2017, 2015, 2020))   # nearest epoch
    return loc, ev

def run_task(args):
    kind, name, path, key, evs, locs = args
    t0 = time.time(); nb = len(SMOD_NAMES) if kind == 'smod' else 1; last = 2 if kind == 'mean' else nb
    res = np.full((len(evs), len(RADII), last), np.nan); RI = (RADII / STEP).astype(int) - 1   # cumulative-bin index of each radius
    with rasterio.open(path) as src:
        T = src.transform; x0, dx, y0, dy = T.c, T.a, T.f, T.e; H, W = src.shape; nod = src.nodata
        dl = RMAX / 111.19 + 0.02
        r0 = max(0, int(np.floor((y0 - (evs.lat_max.max() + dl)) / -dy)))
        r1 = min(H, int(np.ceil((y0 - (evs.lat_min.min() - dl)) / -dy)))
        # column window: span of the task's locations plus the widest buffer half-width in the band
        cmax_lat = np.cos(np.radians(min(89.5, max(abs(evs.lat_min.min()), abs(evs.lat_max.max())) + dl)))
        halfw = int(np.ceil((RMAX / (111.32 * max(cmax_lat, 0.01)) + 0.02) / dx))
        cl = np.floor((locs.lon.values - x0) / dx).astype(int)
        c0, c1 = cl.min() - halfw, cl.max() + halfw + 1
        if c0 < 0 or c1 > W or c1 - c0 >= W: c0, c1 = 0, W            # antimeridian or very wide: full width
        arr = src.read(1, window=Window(c0, r0, c1 - c0, r1 - r0)); Wfull = (c0 == 0 and c1 == W)
        if kind == 'smod':
            cls = np.full(arr.shape, nb - 1, np.int8)
            for k, code in enumerate(SMOD): cls[arr == code] = k
            arr = cls
        else:
            arr = arr.astype(np.float32, copy=False); bad = ~np.isfinite(arr) | (arr < -1e30)
            if nod is not None and np.isfinite(nod): bad |= (arr == nod)
            arr[bad] = 0.0 if kind == 'sum' else np.nan; del bad
        row_lat = y0 + dy * (np.arange(r0, r1) + 0.5)
        for q, e in enumerate(evs.event_ID.values):
            L = locs[locs.event_ID == e]
            ri = np.where((row_lat <= L.lat.max() + dl) & (row_lat >= L.lat.min() - dl))[0]
            if ri.size == 0: continue
            ri0, ri1 = ri[0], ri[-1] + 1
            # per-location column half-widths and global column centres
            pc = np.floor((L.lon.values - x0) / dx).astype(int)
            ph = np.array([int(np.ceil((RMAX / (111.32 * max(np.cos(np.radians(min(89.5, abs(la) + dl))), 0.01)) + 0.02) / dx)) for la in L.lat.values])
            g0, g1 = (pc - ph).min(), (pc + ph).max() + 1
            if Wfull and (g0 < 0 or g1 > W):        # wraps the antimeridian: shift into a padded index space
                arrv = np.concatenate([arr, arr], axis=1); off = W if g0 < 0 else 0; g0 += off; g1 += off; pc = pc + off; base = 0
            else:
                arrv = arr; base = 0 if Wfull else c0
            D = np.full((ri1 - ri0, g1 - g0), np.inf, np.float32)
            for p_lat, p_lon, c, h in zip(L.lat.values, L.lon.values, pc, ph):
                rr = np.where(np.abs(row_lat[ri0:ri1] - p_lat) <= dl)[0]
                if rr.size == 0: continue
                cs = np.arange(c - h, c + h + 1)
                la = np.radians(row_lat[ri0 + rr]).astype(np.float32)[:, None]
                lo_ = np.radians(x0 + dx * (cs + 0.5)).astype(np.float32)[None, :]
                p1, l1 = np.float32(np.radians(p_lat)), np.float32(np.radians(p_lon))
                hh = np.sin((la - p1) / 2) ** 2 + (np.cos(p1) * np.cos(la)) * np.sin((lo_ - l1) / 2) ** 2
                dd = (2 * EARTH_KM) * np.arcsin(np.sqrt(np.clip(hh, 0, 1)))
                blk = D[rr[0]:rr[-1] + 1, (c - h - g0):(c + h + 1 - g0)]
                np.minimum(blk, dd, out=blk)
            ii, jj = np.nonzero(D <= RMAX)
            if ii.size == 0: continue
            dsel = D[ii, jj]
            colidx = (g0 + jj) - base
            colidx = np.clip(colidx, 0, arrv.shape[1] - 1)
            vals = arrv[ri0 + ii, colidx]
            k = np.clip(np.ceil(dsel / STEP) - 1, 0, NB_R).astype(np.int64)
            w = np.cos(np.radians(row_lat[ri0 + ii]))
            sub = vals
            if kind == 'sum':
                res[q, :, 0] = np.cumsum(np.bincount(k, weights=sub.astype(np.float64), minlength=NB_R + 1)[:NB_R])[RI]
            elif kind == 'mean':
                v = sub; ok = np.isfinite(v)
                num = np.cumsum(np.bincount(k[ok], weights=w[ok] * v[ok], minlength=NB_R + 1)[:NB_R])[RI]
                den = np.cumsum(np.bincount(k[ok], weights=w[ok], minlength=NB_R + 1)[:NB_R])[RI]
                tot = np.cumsum(np.bincount(k, weights=w, minlength=NB_R + 1)[:NB_R])[RI]
                with np.errstate(invalid='ignore', divide='ignore'): res[q, :, 0] = num / den; res[q, :, 1] = 100 * den / tot
            else:
                m = np.cumsum(np.bincount(k * nb + sub.astype(np.int64), weights=w, minlength=(NB_R + 1) * nb)[:NB_R * nb].reshape(NB_R, nb), axis=0)[RI]
                with np.errstate(invalid='ignore', divide='ignore'): res[q] = 100 * m / m.sum(axis=1, keepdims=True)
    f = os.path.join(OUT, 'parts', f'{name}__{key}.npy'); tmp = f + '.tmp.npy'
    np.save(tmp, np.column_stack([evs.event_ID.values, res.reshape(len(evs), -1)])); os.replace(tmp, f)
    return name, key, time.time() - t0

def groups(ev):
    out = []
    for b0 in np.arange(-90, 90, g.BAND):
        e = ev[(ev.lat_c >= b0) & (ev.lat_c < b0 + g.BAND)]
        for j in range(0, len(e), 500): out.append((f'{b0:+06.1f}_{j:04d}', e.iloc[j:j + 500]))
    return out

if __name__ == '__main__':
    os.makedirs(os.path.join(OUT, 'parts'), exist_ok=True)
    budget = float(os.environ.get('BUDGET', 0)); t_start = time.time()
    locs, ev = read_events()
    CHUNK = int(os.environ.get('CHUNK', 250))
    def covered(name):
        fs = glob.glob(os.path.join(OUT, 'parts', f'{name}__*[0-9].npy'))
        return set(np.concatenate([np.load(f)[:, 0].astype(int) for f in fs])) if fs else set()
    # Age-group rasters (strip-organised, slow to read) are not unioned: event-level young/old shares
    # are ratio estimates sum(young)/sum(pop) over the event's record-level geodesic buffers (script 16).
    LAYERS = [(k, n, p) for k, n, p in g.layers() if not n.startswith(('pop_young', 'pop_old'))]
    pending = []
    for k, n, p in LAYERS:
        yr = n.split('_')[-1]
        need = ev if not yr.isdigit() else ev[ev.epoch == int(yr)]          # rdi: all events; others: own epoch
        todo = need[~need.event_ID.isin(covered(n))]
        for b0 in np.arange(-90, 90, g.BAND):
            e = todo[(todo.lat_c >= b0) & (todo.lat_c < b0 + g.BAND)]
            e = e.assign(lon_c=locs.groupby('event_ID').lon.mean().reindex(e.event_ID).values).sort_values('lon_c')
            for j in range(0, len(e), CHUNK):
                ee = e.iloc[j:j + CHUNK]; key = f'{b0:+06.1f}_r{int(ee.event_ID.min()):05d}'
                pending.append((k, n, p, key, ee, locs[locs.event_ID.isin(ee.event_ID)]))
    est = lambda t: 45 + 0.03 * len(t[4])
    print(f'events {len(ev)}; pending tasks {len(pending)}', flush=True)
    with Pool(int(os.environ.get('NPROC', 3))) as pool:
        running = []
        while pending or running:
            for r in [r for r in running if r.ready()]:
                n_, k_, dt_ = r.get(); print(f'  done {n_} {k_}: {dt_:.0f}s', flush=True)
            running = [r for r in running if not r.ready()]
            while pending and len(running) < pool._processes:
                nxt = next((t for t in pending if not budget or time.time() - t_start + est(t) < budget), None)
                if nxt is None: pending = []; break
                pending.remove(nxt); running.append(pool.apply_async(run_task, (nxt,)))
            time.sleep(0.5)
    left = sum(int((~(ev if not n.split('_')[-1].isdigit() else ev[ev.epoch == int(n.split('_')[-1])]).event_ID.isin(covered(n))).sum()) for k, n, p in LAYERS)
    print(f'remaining event-layer pairs: {left}', flush=True)
    if left: sys.exit(0)
    out = ev[['event_ID', 'epoch']].copy()
    for kind, name, _ in LAYERS:
        nb = len(SMOD_NAMES) if kind == 'smod' else 1; last = 2 if kind == 'mean' else nb
        A = np.vstack([np.load(f) for f in glob.glob(os.path.join(OUT, 'parts', f'{name}__*[0-9].npy'))])
        A = pd.DataFrame(A[:, 1:], index=A[:, 0].astype(int)); A = A[~A.index.duplicated()]
        a = A.reindex(out.event_ID).to_numpy().reshape(-1, len(RADII), last)
        for j, r in enumerate(RADII.astype(int)):
            if kind == 'sum': out[f'{name}_{r}'] = a[:, j, 0]
            elif kind == 'mean': out[f'rdi_{r}'] = a[:, j, 0]; out[f'rdi_valid_{r}'] = a[:, j, 1]
            else:
                yr = name.split('_')[1]
                for c, cn in enumerate(SMOD_NAMES): out[f'{cn}_{yr}_{r}'] = a[:, j, c]
    # columns for epochs other than the event's own are NaN by design (not computed)
    out.to_csv(os.path.join(OUT, 'events-union-buffers.csv.gz'), index=False)
    print('done', out.shape, flush=True)
