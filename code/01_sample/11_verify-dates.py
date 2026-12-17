# Proposed second geocoding audit.
# Purpose: compare raw-title calendar dates; retain unknown precision absent evidence.
# Inputs: read-only master/raw-name alignment and audit2 date/mega-event lists.
# Outputs: assigned country-agent W2 shard only; no guessed dates or master changes.
from pathlib import Path
import runpy,sys
p=Path(__file__).resolve().parent/'country-worker.py'
v=runpy.run_path(str(p),run_name='country_worker_import')
v['main'](sys.argv[1],sys.argv[2],'w2')
