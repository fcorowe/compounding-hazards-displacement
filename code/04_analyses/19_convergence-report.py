"""Report the final PPML estimates and deletion ranges after convergence screening."""
from pathlib import Path
import hashlib, json, os
from datetime import datetime, timezone

import numpy as np
import pandas as pd

BUILD = Path(os.environ['OUT_DIR'])
OUT = BUILD / 'convergence'
def load(name):return pd.read_csv(OUT/name,keep_default_na=False)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def yes(s):return s.astype(str).str.lower().eq('true')
def run():
    tasks=load('tasks.csv'); flagged=load('flagged-fits.csv')
    warm = load('warm-fits.csv') if len(flagged) else flagged.copy()
    bf=load('main-foc.csv')
    wf=load('warm-foc.csv') if (OUT/'warm-foc.csv').exists() else pd.DataFrame(columns=bf.columns)
    assert len(warm)==len(flagged) and set(warm.task_id)==set(flagged.task_id), 'Incomplete or duplicate warm fits'
    assert set(wf.task_id)==set(warm.loc[yes(warm.converged),'task_id']), 'Missing FOC check for a converged refit'
    assert set(bf.task_id)=={'main-A1','main-B1','main-B0'}, 'Missing main benchmark'
    score=warm.merge(tasks[['task_id','spec']],on='task_id',suffixes=('','_task')).merge(wf,on='task_id',how='left')
    score=score.merge(bf[['task_id','fe_max','regressor_max']].rename(columns={
        'task_id':'benchmark','fe_max':'benchmark_fe_max','regressor_max':'benchmark_regressor_max'}),
        left_on=score['spec'].map(lambda s:'main-'+s),right_on='benchmark')
    score['FE_limit']=10*score.benchmark_fe_max;score['regressor_limit']=10*score.benchmark_regressor_max
    score['FOC_pass']=(pd.to_numeric(score.fe_max,errors='coerce')<=score.FE_limit)&(pd.to_numeric(score.regressor_max,errors='coerce')<=score.regressor_limit)
    score['estimable']=yes(score.converged)&score.FOC_pass
    score['verdict']=np.where(score.estimable,'estimable',np.where(yes(score.converged),'non-estimable: FOC failure','non-estimable: no convergence'))
    score=score.merge(flagged[['task_id','deviance']].rename(columns={'deviance':'cold_deviance'}),on='task_id')
    score['deviance_difference']=score.deviance-score.cold_deviance
    score['higher_deviance_diagnostic']=score.deviance_difference>0
    # Keep the fit diagnostics without identifying the omitted disasters.
    diagnostics = score.copy()
    diagnostics.loc[diagnostics.kind == 'event', ['variant', 'omitted']] = ['Single-event omission', '']
    diagnostics.to_csv(OUT/'convergence-and-foc.csv',index=False)
    excluded=set(score.loc[~score.estimable,'task_id'])
    refits = load('warm-estimates.csv') if len(flagged) else pd.DataFrame(columns=['task_id'])
    flagged_ids = set(flagged.task_id)
    assert set(refits.task_id) == flagged_ids
    tables = {}
    for filename, kind in [('compounding-checks.csv', 'variant'),
                           ('compounding-checks-loco.csv', 'country'),
                           ('megaevent-jackknife.csv', 'event')]:
        table = pd.read_csv(BUILD / filename)
        kinds = ['variant', 'region'] if kind == 'variant' else [kind]
        family = tasks[tasks.kind.isin(kinds) & tasks.task_id.isin(flagged_ids)]
        for task in family.itertuples(index=False):
            fits = refits[refits.task_id == task.task_id]
            if kind == 'event':
                mask = table.event_ID.astype(str) == str(task.omitted)
                fits = fits[fits.term == 'ps1']
            else:
                mask = ((table.variant == task.variant) & (table.spec == task.spec)
                        & (table.estimand == 'PPML'))
                assert set(table.loc[mask, 'term']) == set(fits.term)
            assert mask.sum() == len(fits) > 0
            for fit in fits.itertuples(index=False):
                if kind == 'event':
                    target = mask
                    columns = ['ps1', 'p']
                    values = [fit.ratio, fit.p]
                else:
                    target = mask & (table.term == fit.term)
                    columns = ['est', 'se', 'p', 'n', 'irr', 'lo', 'hi']
                    values = [fit.est, fit.se, fit.p, fit.n, fit.ratio, fit.lo, fit.hi]
                assert target.sum() == 1
                table.loc[target, columns] = np.nan if task.task_id in excluded else values
        table.to_csv(OUT / filename, index=False)
        tables[kind] = table
    omission_summary(tables).to_csv(OUT / 'omission-summary.csv', index=False)
    # Score distributions for each FE family, not only pooled maxima.
    per_fe=[]
    for p in sorted(OUT.glob('*-fe-scores.csv')):
        z=pd.read_csv(p);id=p.name.removesuffix('-fe-scores.csv')
        for ty,g in z.groupby('type'):
            per_fe.append(dict(task_id=id,type=ty,maximum=g.normalised.max(),p99=g.normalised.quantile(.99),groups=len(g)))
    pd.DataFrame(per_fe).to_csv(OUT/'foc-by-fe-family.csv',index=False)
    preservation=json.loads((OUT/'preservation-before.json').read_text())['files']
    changed=[p for p,h in preservation.items() if not Path(p).is_file() or sha(Path(p))!=h]
    (OUT/'preservation-check.json').write_text(json.dumps(dict(at=datetime.now(timezone.utc).isoformat(),files=len(preservation),changed=changed,HTTP_requests=0),indent=2)+'\n')
    assert not changed, 'Protected frozen files changed'

def omission_summary(tables):
    """Summarise estimable deletion fits and count exclusions separately."""
    rows = []

    def add(quantity, spec, estimand, term, group, value='irr', unit=None):
        fits = group.dropna(subset=[value])
        row = dict(quantity=quantity, spec=spec, estimand=estimand, term=term,
                   min=fits[value].min(), max=fits[value].max(),
                   significant=int((fits.p < .05).sum()), total=len(fits),
                   excluded=len(group) - len(fits))
        if unit and len(fits):
            row['min_unit'] = fits.loc[fits[value].idxmin(), unit]
            row['max_unit'] = fits.loc[fits[value].idxmax(), unit]
        rows.append(row)

    for (est, term), group in tables['country'].groupby(['estimand', 'term'], sort=False):
        add('LOCO', 'B1', est, term, group, unit='variant')
    add('Megaevent jackknife', 'B1', 'PPML', 'ps1', tables['event'], 'ps1')
    regions = tables['variant'].query("group == 'region'")
    for (spec, est, term), group in regions.groupby(['spec', 'estimand', 'term'], sort=False):
        add('Region omissions', spec, est, term, group)
        add('Region omissions except South Asia', spec, est, term,
            group[group.variant != 'Without South Asia'])
    return pd.DataFrame(rows)


if __name__ == '__main__':
    run()
