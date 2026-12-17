"""Proposed audit utilities. Reads protected inputs; writes only audit folders."""
from pathlib import Path
import csv, hashlib, json, re, unicodedata, datetime
import pandas as pd

import os
ROOT = Path(os.environ['OUT_DIR'])
OUT=ROOT/'data/geocoding/audit-2026-10-30'
CODE=Path(__file__).resolve().parent
DATA=Path(os.environ['DATA_DIR'])
CACHE=DATA/'outputs/geocoding-audit-2026-10-30'
def save(df,name):
    df.to_csv(OUT/name,index=False,quoting=csv.QUOTE_ALL,na_rep='',encoding='utf-8')
def readable_name(s):
    s=str(s)
    # Repair only a reversible UTF-8-as-Latin-1/CP1252 mojibake sequence.
    for _ in range(2):
        if not any(c in s for c in ['Ã','Â','â€']):break
        fixed=None
        for encoding in ['latin1','cp1252']:
            try:
                candidate=s.encode(encoding).decode('utf-8')
                if candidate!=s:fixed=candidate;break
            except (UnicodeEncodeError,UnicodeDecodeError):pass
        if fixed is None:break
        s=fixed
    return s
def norm(s):
    s=readable_name(s)
    s=unicodedata.normalize('NFKD',str(s)).encode('ascii','ignore').decode().lower()
    s=re.sub(r'\b(province|district|county|prefecture|region|state|department|oblast|governorate|municipality|regency|provincia|provincias|region|regiao|departamento|departement|comuna|commune)\b',' ',s)
    s=re.sub(r'[^a-z0-9]+',' ',s).strip()
    s=re.sub(r'^(?:del|de|da|do)\s+','',s)
    return re.sub(r'\s+',' ',s).strip()
def digest(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def read(name):return pd.read_csv(OUT/name,keep_default_na=False,low_memory=False)
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
