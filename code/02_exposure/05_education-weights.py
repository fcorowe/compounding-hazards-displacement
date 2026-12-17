"""
05_education-weights.py — population weights of Global Data Lab (GDL) regions inside each unit's geodesic footprint.

For every Local unit (single-location record or multi-location event union; UNITS as in script 17) and radius
r in {50, 100, 200} km, returns the WorldPop population (unit's own epoch, 1 km) that falls in each GDL region
(GDL Shapefiles V6.7, rasterised to the WorldPop 30-arcsecond grid by polygon interior, cell-centre rule).
Script 20 joins these weights to the GDL SHDI v10.2 education panel for the year before each event and forms
the population-weighted mean education index of the footprint. Same footprint rule as scripts 13, 14 and 17:
a cell is inside when its centre lies within r km (great circle) of any of the unit's locations.

Inputs: UNITS (CSV), PPP_DIR (ppp_{epoch}_1km_Aggregated.tif), GDL_IDX (Int16 raster of region index,
        same grid as WorldPop; 0 = outside any GDL polygon). Output: OUT (CSV: unit_id, radius, idx, pop).
"""
import os, time, importlib.util
import numpy as np, pandas as pd, rasterio
from multiprocessing import Pool

E = os.environ
spec = importlib.util.spec_from_file_location("cov17", os.path.join(os.path.dirname(os.path.abspath(__file__)), "04_cloud-covariates.py"))
cov17 = importlib.util.module_from_spec(spec); spec.loader.exec_module(cov17)
RADII = cov17.RADII.astype(int); KEEP = {50: 0, 100: 1, 200: 3}

def unit_weights(args):
    uid, epoch, lats, lons = args; rows_out = []
    with rasterio.open(os.path.join(E['PPP_DIR'], f'ppp_{epoch}_1km_Aggregated.tif')) as ps, rasterio.open(E['GDL_IDX']) as gs:
        f = cov17.footprint(ps.transform, ps.height, ps.width, lats, lons)
        if f is None: return rows_out
        rows, cols, D, _ = f
        pop = cov17.read(ps, rows, cols).astype(np.float64); pop[~np.isfinite(pop) | (pop < 0)] = 0
        idx = cov17.read(gs, rows, cols).astype(np.int64)
        for r, j in KEEP.items():
            m = (D <= r) & (pop > 0)
            if not m.any(): continue
            w = np.bincount(idx[m], weights=pop[m])
            for k in np.nonzero(w)[0]: rows_out.append((uid, r, int(k), float(w[k])))
    return rows_out

if __name__ == '__main__':
    u = pd.read_csv(E['UNITS'])
    jobs = [(uid, int(g.epoch.iloc[0]), g.lat.tolist(), g.lon.tolist()) for uid, g in u.groupby('unit_id', sort=False)]
    t0 = time.time(); res = []
    with Pool(int(E.get('NPROC', 4))) as pool:
        for i, r in enumerate(pool.imap_unordered(unit_weights, jobs, chunksize=20)):
            res.extend(r)
            if i % 2000 == 0: print(f'{i}/{len(jobs)} {time.time() - t0:.0f}s', flush=True)
    pd.DataFrame(res, columns=['unit_id', 'radius', 'idx', 'pop']).to_csv(E['OUT'], index=False)
    print('done', len(jobs), 'units', len(res), 'rows', f'{time.time() - t0:.0f}s', flush=True)
