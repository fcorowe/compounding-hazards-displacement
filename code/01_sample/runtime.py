"""Audit2 paths/utilities. Never writes protected inputs."""
from pathlib import Path
import pandas as pd,json,csv,hashlib,datetime,re,unicodedata
import os
ROOT = Path(os.environ['OUT_DIR'])
OUT=ROOT/'data/geocoding/audit2-2026-10-31'
OLD=ROOT/'data/geocoding/audit-2026-10-30'
DATA=Path(os.environ['DATA_DIR'])
CACHE=DATA/'outputs/geocoding-audit2-2026-10-31'
OLD_CACHE=DATA/'outputs/geocoding-audit-2026-10-30'
def read(p):return pd.read_csv(p,keep_default_na=False,low_memory=False)
def save(d,p):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);d.to_csv(p,index=False,quoting=csv.QUOTE_ALL,encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read_review_sheet(path):
 # Preserve the original file: Excel exports may mix UTF-8 with isolated legacy symbols.
 import io
 raw=Path(path).read_bytes()
 text=raw.decode('utf-8-sig',errors='surrogateescape')
 text=''.join(bytes([ord(c)-0xdc00]).decode('mac_roman') if 0xdc80<=ord(c)<=0xdcff else c for c in text)
 d=pd.read_csv(io.StringIO(text),keep_default_na=False,low_memory=False)
 if not {'fid','decision'}.issubset(d.columns):raise ValueError('Review sheet headers unavailable; do not overwrite or infer decisions')
 return d
def decided():
 d=read_review_sheet(OLD/'correction-approvals.csv')
 fids=set(d.loc[d.decision.astype(str).str.strip().ne(''),'fid'].astype(int))
 tonight=OUT/'approvals-template.csv'
 if tonight.exists():
  reviewed=read_review_sheet(tonight)
  fids.update(reviewed.loc[reviewed.decision.astype(str).str.strip().ne(''),'fid'].astype(int))
 return d,sorted(fids)
def group(country,region=''):
 if country in ['India','Bangladesh','Pakistan','Nepal','Bhutan','Sri Lanka','Maldives','Afghanistan']:return 'south-asia'
 if region=='East Asia & Pacific' or country in ['China','Japan','Philippines','Indonesia','Vietnam','Malaysia','Thailand','Myanmar','Lao PDR','Cambodia','Timor-Leste','Papua New Guinea','Australia','New Zealand','Fiji','Vanuatu','South Korea','North Korea','Taiwan']:return 'east-asia-pacific'
 if region=='Sub-Saharan Africa':return 'sub-saharan-africa'
 if region=='The Americas' or country in ['United States','Canada','Mexico','Brazil','Colombia','Peru','Chile','Argentina','Ecuador','Venezuela']:return 'americas'
 return 'europe-central-asia-mena'
