# Proposed second geocoding audit.
# Purpose: run independent offline country checks, W3a first, then W1 and W3b.
# Inputs: audit2 worklists, read-only original snapshots and cached geographic references.
# Outputs: only assigned country-agent shard files in audit2; no master/model changes.
from pathlib import Path
import runpy,sys
p=Path(__file__).resolve().parent/'country-worker.py'
v=runpy.run_path(str(p),run_name='country_worker_import')
group=sys.argv[1];agent=sys.argv[2]
for workstream in ['w3a','w1','w3b']:v['main'](group,agent,workstream)
