"""
04_cloud-covariates.py — geodesic-buffer covariates computed from provider copies of the inputs.

Used for (i) records and events whose locations changed after re-geocoding (corrected coordinates,
river names expanded to riparian provinces, dropped foreign/non-geographic locations) and (ii) the
healthcare-access covariate for all Local records and events. Same method as scripts 13/14: a cell is
inside an r-km footprint when its centre lies within r km (great circle) of any of the unit's locations.

Inputs (paths via environment variables):
  UNITS      CSV: unit_id, kind (record|event), epoch, full (0/1), lat, lon (one row per location)
  PPP_DIR    WorldPop 1 km ppp_{epoch}_1km_Aggregated.tif (identical in size to the POPMOVE copies)
  AGE5_DIR   age5_{young,old,total}_{epoch}.tif: WorldPop 5-arcmin age-sex mosaics summed to <15, >=65, all
  SMOD_DIR   GHS_SMOD_E{epoch}_GLOBE_R2023A_4326_30ss_V2_0.tif
  GRDI       povmap-grdi-v1.tif
  HC         MAP motorised travel time to healthcare 2019 (VRT of WCS tiles), minutes
Age shares use the 5-arcmin mosaics because the 1 km age totals (strip-organised, ~0.9 GB each) could not be
transferred from POPMOVE; buffers of >= 50 km contain >= ~30 such cells. Validated against 1 km values (script log).
Healthcare: population-weighted (WorldPop 2020) mean of log(1 + minutes) and population share beyond 60 min.
Output: OUT CSV, one row per unit.
"""
import os, sys, time
import numpy as np, pandas as pd, rasterio
from rasterio.windows import Window
from multiprocessing import Pool

RADII = np.array([50, 100, 150, 200, 250, 300.]); RMAX = RADII.max(); STEP = 50.0; NB = 6; EARTH = 6371.0088
SMOD = {30: 'urban_centre', 23: 'urban_dense', 22: 'urban_semi_dense', 21: 'suburban', 13: 'rural_cluster', 12: 'rural_low', 11: 'rural_vlow', 10: 'water'}
SMOD_NAMES = list(SMOD.values()) + ['nodata']
E = os.environ

def footprint(T, H, W, lats, lons):
    """rows (slice), cols (array, wrapped), D (km, min distance to any location) on a regular lon/lat grid."""
    x0, dx, y0, dy = T.c, T.a, T.f, T.e; dl = RMAX / 111.19 + 0.02
    r0 = max(0, int(np.floor((y0 - (max(lats) + dl)) / -dy))); r1 = min(H, int(np.ceil((y0 - (min(lats) - dl)) / -dy)))
    if r1 <= r0: return None
    row_lat = y0 + dy * (np.arange(r0, r1) + 0.5)
    pc = np.floor((np.asarray(lons) - x0) / dx).astype(int)
    ph = np.array([int(np.ceil((RMAX / (111.32 * max(np.cos(np.radians(min(89.5, abs(la) + dl))), 0.01)) + 0.02) / dx)) for la in lats])
    ph = np.minimum(ph, W // 2)
    g0, g1 = (pc - ph).min(), (pc + ph).max() + 1
    if g1 - g0 > W: g0, g1 = 0, W
    D = np.full((r1 - r0, g1 - g0), np.inf, np.float32)
    la = np.radians(row_lat).astype(np.float32)[:, None]
    for p_lat, p_lon, c, h in zip(lats, lons, pc, ph):
        rr = np.where(np.abs(row_lat - p_lat) <= dl)[0]
        if rr.size == 0: continue
        cs = np.arange(max(c - h, g0), min(c + h + 1, g1))
        lo = np.radians(x0 + dx * (cs + 0.5)).astype(np.float32)[None, :]
        p1, l1 = np.float32(np.radians(p_lat)), np.float32(np.radians(p_lon))
        hh = np.sin((la[rr] - p1) / 2) ** 2 + (np.cos(p1) * np.cos(la[rr])) * np.sin((lo - l1) / 2) ** 2
        dd = (2 * EARTH) * np.arcsin(np.sqrt(np.clip(hh, 0, 1)))
        blk = D[rr[0]:rr[-1] + 1, cs[0] - g0:cs[-1] + 1 - g0]; np.minimum(blk, dd, out=blk)
    return slice(r0, r1), np.arange(g0, g1), D, row_lat

def read(src, rows, cols):
    W = src.width; c = cols % W
    if c[0] <= c[-1] and c[-1] - c[0] + 1 == c.size:
        return src.read(1, window=Window(int(c[0]), rows.start, int(c.size), rows.stop - rows.start))
    full = src.read(1, window=Window(0, rows.start, W, rows.stop - rows.start)); return full[:, c]

def bins(D):
    k = np.clip(np.ceil(D / STEP) - 1, 0, NB).astype(np.int64); return k

def cum(k, w, mask=None):
    if mask is not None: k, w = k[mask], w[mask]
    return np.cumsum(np.bincount(k, weights=w, minlength=NB + 1)[:NB])

def unit_stats(args):
    uid, epoch, full, lats, lons = args; out = {'unit_id': uid}
    def fp(src): return footprint(src.transform, src.height, src.width, lats, lons)
    # healthcare (all units): population-weighted with WorldPop 2020
    with rasterio.open(os.path.join(E['PPP_DIR'], 'ppp_2020_1km_Aggregated.tif')) as ps, rasterio.open(E['HC']) as hs:
        f = fp(ps)
        if f is not None:
            rows, cols, D, row_lat = f
            pop = read(ps, rows, cols).astype(np.float64); pop[~np.isfinite(pop) | (pop < 0)] = 0
            lon_c = ps.transform.c + ps.transform.a * (cols + 0.5)
            hr = np.floor((hs.transform.f - row_lat) / -hs.transform.e).astype(int)
            hc_ = np.floor((((lon_c + 180) % 360) - 180 - hs.transform.c) / hs.transform.a).astype(int) % hs.width
            ok_r = (hr >= 0) & (hr < hs.height)
            hc = np.full(pop.shape, np.nan)
            if ok_r.any():
                r0, r1 = hr[ok_r].min(), hr[ok_r].max() + 1
                blk = read(hs, slice(int(r0), int(r1)), np.arange(hc_.min(), hc_.max() + 1)) if hc_.max() - hc_.min() < hs.width - 1 else hs.read(1, window=Window(0, int(r0), hs.width, int(r1 - r0)))
                base = hc_.min() if blk.shape[1] < hs.width else 0
                sub = blk[np.clip(hr - r0, 0, blk.shape[0] - 1)][:, np.clip(hc_ - base, 0, blk.shape[1] - 1)].astype(np.float64)
                sub[~ok_r, :] = np.nan; sub[(sub < 0) | ~np.isfinite(sub)] = np.nan
                hc = sub
            k = bins(D); valid = np.isfinite(hc) & (pop > 0)
            wpop = cum(k.ravel(), pop.ravel(), valid.ravel())
            wlog = cum(k.ravel(), (pop * np.log1p(np.where(valid, hc, 0))).ravel(), valid.ravel())
            wgt = cum(k.ravel(), (pop * (np.where(valid, hc, 0) > 60)).ravel(), valid.ravel())
            tot = cum(k.ravel(), pop.ravel())
            for j, r in enumerate(RADII.astype(int)):
                out[f'hc_logmin_{r}'] = wlog[j] / wpop[j] if wpop[j] > 0 else np.nan
                out[f'hc_share60_{r}'] = 100 * wgt[j] / wpop[j] if wpop[j] > 0 else np.nan
                out[f'hc_popcov_{r}'] = 100 * wpop[j] / tot[j] if tot[j] > 0 else np.nan
    if not full: return out
    # population (own epoch, 1 km)
    with rasterio.open(os.path.join(E['PPP_DIR'], f'ppp_{epoch}_1km_Aggregated.tif')) as s:
        f = fp(s)
        if f is not None:
            rows, cols, D, _ = f; a = read(s, rows, cols).astype(np.float64); a[~np.isfinite(a) | (a < 0)] = 0
            c = cum(bins(D).ravel(), a.ravel())
            for j, r in enumerate(RADII.astype(int)): out[f'pop_{r}'] = c[j]
    # age shares (own epoch, 5 arcmin ratio estimate)
    num = {}
    for kname in ('young', 'old', 'total'):
        with rasterio.open(os.path.join(E['AGE5_DIR'], f'age5_{kname}_{epoch}.tif')) as s:
            f = fp(s)
            if f is None: num[kname] = np.full(NB, np.nan); continue
            rows, cols, D, _ = f; a = read(s, rows, cols).astype(np.float64); a[~np.isfinite(a) | (a < 0)] = 0
            num[kname] = cum(bins(D).ravel(), a.ravel())
    for j, r in enumerate(RADII.astype(int)):
        t = num['total'][j]
        out[f'per_young_{r}'] = 100 * num['young'][j] / t if t > 0 else np.nan
        out[f'per_old_{r}'] = 100 * num['old'][j] / t if t > 0 else np.nan
    # degree of urbanisation (own epoch), area-weighted class shares
    with rasterio.open(os.path.join(E['SMOD_DIR'], f'GHS_SMOD_E{epoch}_GLOBE_R2023A_4326_30ss_V2_0.tif')) as s:
        f = fp(s)
        if f is not None:
            rows, cols, D, row_lat = f; a = read(s, rows, cols)
            cls = np.full(a.shape, len(SMOD_NAMES) - 1, np.int64)
            for kk, code in enumerate(SMOD): cls[a == code] = kk
            w = np.broadcast_to(np.cos(np.radians(row_lat))[:, None], a.shape)
            k = bins(D); m = np.bincount((k * len(SMOD_NAMES) + cls).ravel(), weights=w.ravel(), minlength=(NB + 1) * len(SMOD_NAMES))
            m = np.cumsum(m[:NB * len(SMOD_NAMES)].reshape(NB, len(SMOD_NAMES)), axis=0)
            for j, r in enumerate(RADII.astype(int)):
                for cc, cn in enumerate(SMOD_NAMES): out[f'{cn}_{r}'] = 100 * m[j, cc] / m[j].sum() if m[j].sum() > 0 else np.nan
    # relative deprivation (static), area-weighted mean and valid-area share
    with rasterio.open(E['GRDI']) as s:
        f = fp(s)
        if f is not None:
            rows, cols, D, row_lat = f; a = read(s, rows, cols).astype(np.float64)
            ok = np.isfinite(a) & (a != s.nodata) & (a >= 0)
            w = np.broadcast_to(np.cos(np.radians(row_lat))[:, None], a.shape); k = bins(D).ravel()
            num = cum(k, (w * np.where(ok, a, 0)).ravel(), ok.ravel()); den = cum(k, w.ravel(), ok.ravel()); tot = cum(k, w.ravel())
            for j, r in enumerate(RADII.astype(int)):
                out[f'rdi_{r}'] = num[j] / den[j] if den[j] > 0 else np.nan; out[f'rdi_valid_{r}'] = 100 * den[j] / tot[j]
    return out

if __name__ == '__main__':
    u = pd.read_csv(E['UNITS'])
    jobs = [(uid, int(g.epoch.iloc[0]), int(g.full.iloc[0]), g.lat.tolist(), g.lon.tolist()) for uid, g in u.groupby('unit_id', sort=False)]
    t0 = time.time(); res = []
    with Pool(int(E.get('NPROC', 2))) as pool:
        for i, r in enumerate(pool.imap_unordered(unit_stats, jobs, chunksize=20)):
            res.append(r)
            if i % 1000 == 0: print(f'{i}/{len(jobs)} {time.time() - t0:.0f}s', flush=True)
    pd.DataFrame(res).to_csv(E['OUT'], index=False); print('done', len(res), f'{time.time() - t0:.0f}s', flush=True)
