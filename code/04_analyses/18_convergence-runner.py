"""Run the PPML specifications and refit models that reach the iteration limit."""
from pathlib import Path
import csv, hashlib, json, os, re, subprocess, sys, time
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
BUILD = Path(os.environ['OUT_DIR'])
OUT = BUILD / 'convergence'

def now(): return datetime.now(timezone.utc).isoformat()
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f, 'sha256').hexdigest()
def read(p):
    with p.open() as f: return list(csv.DictReader(f))
def write(p, rows, columns=None):
    with p.open('w') as f:
        w = csv.DictWriter(f, fieldnames=columns or list(rows[0])); w.writeheader(); w.writerows(rows)
def save(name, value):
    p=OUT/name; tmp=p.with_suffix(p.suffix+'.writing')
    tmp.write_text(json.dumps(value,indent=2)+'\n'); tmp.replace(p)

def prepare():
    for d in ['logs','models','tmp','r-config','r-cache']: (OUT/d).mkdir(parents=True,exist_ok=True)
    assert not (OUT/'preregistered-rule.json').exists(), 'Do not reset a previous run'
    save('preregistered-rule.json',dict(at=now(),decision='16 November 2026',
        inputs='Stage 1 model inputs',
        inventory='Fit PPML with glm.iter=200 and record convergence for each specification',
        rule='One warm refit of each flagged fit, glm.iter=1000; all other settings unchanged',
        warm_start='fixest etastart = main-model X beta plus estimated country-year and 1-degree place FE; coefficients and FE jointly transported in the linear predictor',
        main='Unperturbed A1/B1/B0 at original settings; references must converge',
        variant_grids='Transport original main linear predictors; target FE/grid is estimated by the original IRLS algorithm',
        unavailable_FE='Zero for levels removed from the reference estimation, explicitly counted; missing-covariate rows excluded by original fixest rules',
        convergence='fixest convStatus plus FOC criterion; otherwise non-estimable',
        independent_check='First-order-condition checks for each converged refit and main fit',
        FOC={'FE':'abs(sum(y-mu))/sum(y) within country-year/place groups; maximum and p99',
             'regressor':'abs(sum((y-mu)*x))/sum(abs(y*x)); maximum',
             'acceptance':'Both maxima <=10 times the respective main-fit maxima for the same A1/B1/B0 specification'},
        settings={'R':'4.4.2','fixest':'0.13.2','nthreads':1,'fixef.tol':1e-6,'glm.tol':1e-8,'cluster':'Country','CI':'exp(beta +/- 1.96 SE)'},
        provider_requests=0,frozen_files_edited=False))
    protected = list((ROOT/'results/tables').rglob('*.csv')) + list(BUILD.glob('*.rds'))
    save('preservation-before.json',{'at':now(),'files':{str(p):sha(p) for p in protected if p.is_file()}})
    tasks=[]
    def add(kind,variant,spec,omitted='',dataset='main',cellvar='cell'):
        task_id=f'main-{spec}' if kind=='main' else f'fit-{len(tasks):03d}'
        tasks.append(dict(task_id=task_id,kind=kind,variant=variant,omitted=omitted,spec=spec,dataset=dataset,cellvar=cellvar))
    for s in ['A1','B1','B0']: add('main','Main',s)
    variants=read(BUILD/'compounding-checks.csv')
    seen=set()
    for r in variants:
        if r['estimand']!='PPML' or r['variant']=='Main':continue
        key=(r['group'],r['variant'],r['spec'])
        if key in seen:continue
        seen.add(key);v=r['variant']
        dataset={'Radius 50 km':'r50','Radius 200 km':'r200','Window 31–730 days':'w730'}.get(v,'main')
        cellvar={'Place cell 0.5°':'cell05','Place cell 2°':'cell2'}.get(v,'cell')
        add('region' if r['group']=='region' else 'variant',v,r['spec'],v.removeprefix('Without ') if r['group']=='region' else '',dataset,cellvar)
    seen=set()
    for r in read(BUILD/'compounding-checks-loco.csv'):
        if r['variant'] in seen:continue
        seen.add(r['variant']);add('country',r['variant'],'B1',r['variant'])
    for r in read(BUILD/'megaevent-jackknife.csv'):
        add('event',f"Without event {r['event_ID']}",'B1',r['event_ID'])
    write(OUT/'tasks.csv',tasks)
    return tasks

def env():
    return dict(os.environ,
        R_USER_CONFIG_DIR=str(OUT/'r-config'),R_USER_CACHE_DIR=str(OUT/'r-cache'),XDG_CACHE_HOME=str(OUT/'r-cache'),
        TMPDIR=str(OUT/'tmp'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',LANG='C.UTF-8',PYTHONDONTWRITEBYTECODE='1')

def launch(mode,shard=None):
    label=mode+('' if shard is None else f'-{shard}');f=(OUT/'logs'/f'{label}.log').open('w')
    cmd=['Rscript', str(ROOT/'code/04_analyses/17_convergence-worker.R'),str(ROOT),mode]
    if shard is not None:cmd.append(str(shard))
    p=subprocess.Popen(cmd,env=env(),cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL)
    return p,f

def wait(workers,stage,total):
    while True:
        states=[dict(pid=p.pid,exit=p.poll()) for p,f in workers]
        files=list(OUT.glob('inventory-*.csv')) if stage=='inventory' else []
        count=sum(len(read(p)) for p in files)
        save('progress.json',dict(at=now(),stage=stage,completed=count,total=total,workers=states,HTTP_requests=0))
        if all(x['exit'] is not None for x in states):break
        time.sleep(10)
    for p,f in workers:
        f.close()
        if p.returncode:raise RuntimeError(f'{stage} worker {p.pid} exited {p.returncode}; see logs')

def run():
    tasks=prepare();wait([launch('main')],'main',3)
    mains=read(OUT/'main-fits.csv');assert all(r['converged']=='TRUE' for r in mains), 'Main reference did not converge'
    wait([launch('inventory',s) for s in range(4)],'inventory',len(tasks)-3)
    finish_inventory(tasks)

def finish_inventory(tasks):
    rows=sum((read(p) for p in sorted(OUT.glob('inventory-*.csv'))),[])
    expected={t['task_id'] for t in tasks if t['kind']!='main'}
    assert {r['task_id'] for r in rows}==expected and len(rows)==len(expected), 'Missing or duplicate model fits'
    for s in range(4):
        saved=read(OUT/f'inventory-{s}.csv')
        logged=[line.split()[1] for line in (OUT/f'logs/inventory-{s}.log').read_text().splitlines() if line.startswith('DONE ')]
        assert [r['task_id'] for r in saved]==logged, 'Checkpoint missing a DONE acknowledgement'
    write(OUT/'inventory.csv',rows)
    flagged=[r for r in rows if r['converged']!='TRUE']
    # Only the solver status from this run selects models for a warm start.
    write(OUT/'flagged-fits.csv', flagged, list(rows[0]))
    if flagged:
        assert not (OUT/'warm-fits.csv').exists(), 'Do not repeat a warm refit'
        wait([launch('warm')], 'warm', len(flagged))
    save('progress.json',dict(at=now(),stage='fits_complete_report_pending',flagged=len(flagged),HTTP_requests=0))

if __name__=='__main__':
    try:
        if '--resume-completed-inventory' in sys.argv:finish_inventory(read(OUT/'tasks.csv'))
        else:run()
    except Exception as e:
        save('failure.json',dict(at=now(),error=str(e),HTTP_requests=0));raise
