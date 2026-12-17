# Third geocoding pass (proposed audit).
# Purpose: Verify workbook/master alignment and parse locations with parent context.
# Inputs: Read-only master GeoPackage, IDMC workbooks and prior geocoding tables.
# Outputs: Audit-folder parsing, alignment, master-snapshot and input-checksum files.
# All corrections remain proposals; protected inputs and models are unchanged.
"""Audit workbook/master alignment and parse location strings without modifying inputs.
Inputs: master GPKG, IDMC workbooks, previous geocoding tables. Outputs: audit folder only.
Character spans are zero-based half-open offsets in the processed Location string.
"""
from pathlib import Path
import os
_AUDIT_DIR = Path(__file__).resolve().parent
exec(compile((_AUDIT_DIR / 'audit-common.py').read_text(),
             str(_AUDIT_DIR / 'audit-common.py'), 'exec'))
import sqlite3,struct,math
import geopandas as gpd
from shapely import from_wkb
master=DATA/'outputs/event-locations/unique-locations/unique-locations-all-divided.gpkg'
processed=DATA/'outputs/internal-displacements/Processed_IDMC_Disasters_Internal_Displacements.xlsx'
raw=DATA/'inputs/internal-displacements/Raw_Data_IDMC_GIDD_Disasters_Internal_Displacements.xlsx'
inputs=[master,processed,raw,DATA/'audit/split-location-fragments.csv']+list((ROOT/'data/geocoding').glob('*.csv'))
inputs+=list((DATA/'outputs/analysis-sample').glob('geocode-*.csv'))
inputs += [DATA/'outputs/analysis-sample'/n for n in ['final-locations.csv.gz','final-records.csv','local-events.rds']]
manifest=[]
for p in inputs:
    if p.exists():manifest.append(dict(path=str(p),bytes=p.stat().st_size,sha256=digest(p)))
save(pd.DataFrame(manifest),'input-checksums-before.csv')
for p in (ROOT/'data/geocoding').glob('*.csv'):
    d=pd.read_csv(p);print('Prior pass reviewed',p.name,len(d),flush=True)
c=sqlite3.connect('file:'+str(master)+'?mode=ro&immutable=1',uri=True)
t=c.execute('select table_name from gpkg_contents').fetchone()[0]
m=pd.read_sql_query('select * from "'+t+'" order by fid',c)
def point(b):
    flags=b[3];off=8+{0:0,1:32,2:48,3:48,4:64}[(flags>>1)&7]
    p=from_wkb(b[off:]);return p.x,p.y
m[['lon','lat']]=pd.DataFrame(m['geom'].map(point).tolist(),index=m.index);m=m.drop(columns='geom')
save(m,'master-snapshot.csv')
x=pd.ExcelFile(processed)
wb=pd.read_excel(x,sheet_name='Processed_Dataset')
schema=[]
for sn in x.sheet_names:
    z=pd.read_excel(x,sheet_name=sn);schema.append(dict(sheet=sn,rows=len(z),columns=list(z.columns)))
(OUT/'workbook-schema.json').write_text(json.dumps(schema,indent=2,default=str))
wb=wb[wb.Location.notna()].reset_index(drop=True);wb['event_ID']=range(1,len(wb)+1)
print('workbook columns',list(wb.columns),flush=True)
def getcol(candidates):
    for z in candidates:
        if z in wb:return z
    raise ValueError('Missing field '+str(candidates))
disp=getcol(['Internal Displacements','Internal.Displacements','Disaster Internal Displacements'])
date=getcol(['Event Date (Start)','Event Date (start)','Event.Date..Start.','Date of Event (start)'])
eventcol=next((s for s in wb if norm(s)=='event name'),None)
def split_top(s,start=0,end=None):
    end=len(s) if end is None else end;depth=0;last=start;i=start;out=[]
    while i<end:
        if s[i]=='(':depth+=1
        elif s[i]==')':depth=max(0,depth-1)
        if depth==0:
            mt=re.match(r'[,;]|\s+(?:and|&)\s+',s[i:end])
            if mt:
                out.append((last,i));i+=len(mt.group());last=i;continue
        i+=1
    out.append((last,end));return [(a,b) for a,b in out if s[a:b].strip()]
haz=re.compile(r'\b(?:floods?|wildfires?|fire|typhoon|hurricane|cyclone|storm|ts|landslides?|complex)\b|\s*-?\s*\d{1,2}/\d{1,2}/\d{4}',re.I)
def parse(s):
    out=[]
    for a,b in split_top(s):
        chunk=s[a:b];mt=re.fullmatch(r'\s*(.*?)\s*\((.*)\)\s*',chunk,re.S)
        if mt:
            parent=mt.group(1).strip();base=a+mt.start(2)
            spans=split_top(s,base,a+mt.end(2))
        else:parent='';spans=[(a,b)]
        for l,r in spans:
            original=s[l:r];words='; '.join(haz.findall(original));name=haz.sub(' ',original).strip(' ()-:')
            out.append(dict(place_name=name,parent_context=parent,span_start=l,span_end=r,hazard_words=words,original_piece=original))
    return out
events=[];pieces=[];parses=[];fail=[]
for _,w in wb.iterrows():
    eid=int(w.event_ID);s=str(w.Location);old=list(re.finditer(r'[^,]+|(?<=,)(?=,)',s));new=parse(s)
    mm=m[m.event_ID==eid];latcols=[z for z in wb if re.fullmatch(r'Latitude\d+',str(z))]
    nlat=sum(pd.notna(w[z]) for z in latcols)
    expected=[]
    for j,oldp in enumerate(old,1):
        la=w.get('Latitude'+str(j));lo=w.get('Longitude'+str(j))
        if pd.notna(la) and pd.notna(lo):expected.append((j,oldp,la,lo))
    nmatch=len(expected)==len(mm)
    checks=[]
    for _,z in mm.iterrows():
        checks.append(str(z.Country)==str(w.Country) and int(z.Year)==int(w.Year) and abs(float(z['Internal.Displacements_original'])-float(w[disp]))<0.01 and pd.to_datetime(z['Event.Date..Start.']).date()==pd.to_datetime(w[date]).date())
    valid=bool(len(mm) and all(checks) and nmatch)
    events.append(dict(event_ID=eid,master_rows=len(mm),comma_pieces=len(old),latitude_columns_nonmissing=nlat,coordinate_pairs=len(expected),parsed_places=len(new),fields_match=bool(checks and all(checks)),row_alignment_match=nmatch,verified=valid,original_location=s,event_name=str(w[eventcol]) if eventcol else '',missing_allocated_displacement=float(w[disp])*(1-len(mm)/len(old)) if old else 0))
    if not valid:fail.append(events[-1])
    rowmap={}
    for (_,z),entry in zip(mm.iterrows(),expected):
        j,sp,la,lo=entry
        coordinate_match=abs(z.lat-float(la))<1e-7 and abs(z.lon-float(lo))<1e-7
        text_match=str(z.Location).strip()==sp.group().strip()
        pieces.append(dict(fid=int(z.fid),event_ID=eid,old_piece_index=j,original_location=s,original_piece=sp.group(),span_start=sp.start(),span_end=sp.end(),comma_pieces=len(old),latitude_columns_nonmissing=nlat,parsed_places=len(new),piece_count_mismatch=len(old)!=nlat,coordinate_match=coordinate_match,text_match=text_match,fields_match=all(checks),evidence_status='verified' if coordinate_match and text_match and all(checks) and nmatch else 'unresolved'))
        rowmap[int(z.fid)]=(sp.start(),sp.end())
    for j,z in enumerate(new,1):
        fids=[fid for fid,(a,b) in rowmap.items() if a<z['span_end'] and b>z['span_start']]
        parses.append(dict(event_ID=eid,place_index=j,master_fids=';'.join(map(str,fids)),original_location=s,event_name=str(w[eventcol]) if eventcol else '',Country=str(w.Country),Year=w.Year,**z))
save(pd.DataFrame(events),'alignment-events.csv');save(pd.DataFrame(fail,columns=pd.DataFrame(events).columns),'alignment-failures.csv')
save(pd.DataFrame(pieces),'parse-audit.csv');save(pd.DataFrame(parses),'parsed-places.csv')
print('PARSE COMPLETE',len(m),len(pieces),len(parses),'failed events',len(fail),flush=True)
