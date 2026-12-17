# Third geocoding pass (proposed audit).
# Purpose: Classify parsed locations and derive the event-name lexicon.
# Inputs: Audit parsed places/master snapshot and read-only processed/raw IDMC workbooks.
# Outputs: Audit-folder classifications, lexicon and source-alignment diagnostics.
# All corrections remain proposals; protected inputs and models are unchanged.
"""Data-derived event-name lexicon and cautious place classification.
Inputs: parsed places, original workbooks. Outputs: audit-folder CSVs only.
"""
from pathlib import Path
import os
_AUDIT_DIR = Path(__file__).resolve().parent
exec(compile((_AUDIT_DIR / 'audit-common.py').read_text(),
             str(_AUDIT_DIR / 'audit-common.py'), 'exec'))
import pycountry
p=read('parsed-places.csv');m=read('master-snapshot.csv')
wb=pd.read_excel(DATA/'outputs/internal-displacements/Processed_IDMC_Disasters_Internal_Displacements.xlsx')
raw=pd.read_excel(DATA/'inputs/internal-displacements/Raw_Data_IDMC_GIDD_Disasters_Internal_Displacements.xlsx')
# Verify positional correspondence before borrowing event names; never merge on ambiguous totals.
aliases={'Abyei Area':'Abyei','Bahamas, The':'The Bahamas','Gambia, The':'The Gambia','Congo, Dem. Rep.':'Democratic Republic Of The Congo','Congo, Rep':'Republic Of The Congo','Egypt, Arab Rep.':'Egypt','Hong Kong SAR, China':'Hong Kong','Iran, Islamic Rep.':'Iran','Korea, Dem. Rep.':'North Korea','Korea, Rep.':'South Korea','Macao SAR, China':'Macau','Macedonia, FYR':'North Macedonia','Micronesia, Fed. Sts.':'Micronesia','St. Kitts and Nevis':'Saint Kitts And Nevis','St. Lucia':'Saint Lucia','St. Martin (French part)':'Saint Martin (French Part)','St. Vincent and the Grenadines':'Saint Vincent And The Grenadines','Taiwan, China':'Taiwan','Venezuela, RB':'Venezuela','Virgin Islands (U.S.)':'Virgin Islands (USA)','Yemen, Rep.':'Yemen','Russian Federation':'Russia','Réunion':'Reunion'}
def country(s):
    s=aliases.get(s,s)
    try:return pycountry.countries.lookup(s).alpha_3
    except LookupError:return norm(aliases.get(s,s))
ok=(wb.Year.eq(raw.Year)&wb['Event Date (Start)'].eq(raw['Date of Event (start)'])&wb['Internal Displacements'].eq(raw['Disaster Internal Displacements'])&wb.Country.map(country).eq(raw.Country.map(country))) if len(wb)==len(raw) else pd.Series(False,index=wb.index)
wb['raw_row']=range(1,len(wb)+1);wb['event_name']=raw['Event Name'].where(ok,'') if len(wb)==len(raw) else '';wb['raw_join_verified']=ok
wb=wb[wb.Location.notna()].reset_index(drop=True);wb['event_ID']=range(1,len(wb)+1)
save(wb[['event_ID','raw_row','raw_join_verified','event_name']],'raw-name-alignment.csv')
names=wb.set_index('event_ID').event_name.to_dict();p['event_name']=p.event_ID.map(names).fillna('')
lex=[];patterns=[r'\b(?:Typhoon|Hurricane|Cyclone|Tropical Storm|TS)\s+([A-Za-z][A-Za-z -]{1,35}?)(?=\s*[:(,;\d-]|$)',r'\b([A-Za-z][A-Za-z -]{1,40}?)\s+(?:Fire|Complex)\b']
storm_head=re.compile(r'''\b(?:Typhoon|Hurricane|Cyclone|Tropical\s+Storm|Storm|TS)\b\s*(?:named\s+|called\s+)?['"“”‘’(]*\s*([A-Za-z]+(?:-[A-Za-z]+)*)''',re.I)
stop_storm={'in','at','of','near','and','the','a','an','from','season','warning','force','storm','severe','flood','wind','winds','strong','tropical','super','category','named','called'}
for _,r in p.iterrows():
    n=norm(r.place_name)
    if not n:continue
    event=r.event_name
    for mt in storm_head.finditer(event):
        candidate=norm(mt.group(1));named={candidate}
        alias=re.match(r'''\s*['"“”‘’]*\s*(?:\(|/|aka\s+|also\s+known\s+as\s+)\s*([A-Za-z]+(?:-[A-Za-z]+)*)''',event[mt.end():])
        if alias:named.add(norm(alias.group(1)))
        if candidate not in stop_storm and n in named and n!=norm(r.Country):
            lex.append(dict(token=n,Country=r.Country,Year=r.Year,event_ID=r.event_ID,source='raw IDMC named-cyclone prefix/alias, verified row alignment',evidence=event,evidence_status='inferred'))
    supplied={'sendong','parma','habagat','thomas','rye','skirball','lilac','brimstone','douglas complex','government flats complex','east peak','black forest'}
    if n in supplied and re.search(r'\b'+re.escape(n)+r'\b',norm(event)) and re.search(r'fire|storm|typhoon|monsoon|cyclone',event,re.I):
        lex.append(dict(token=n,Country=r.Country,Year=r.Year,event_ID=r.event_ID,source='audit brief candidate corroborated in raw IDMC hazard context',evidence=event,evidence_status='inferred'))
    # A lexicon entry requires this record's original event text to supply a hazard context.
    for pat in patterns:
        for mt in re.finditer(pat,event,re.I):
            extracted=norm(mt.group(1))
            if n==extracted or (len(n)>2 and n in extracted.split('  ')):
                lex.append(dict(token=n,Country=r.Country,Year=r.Year,event_ID=r.event_ID,source='raw IDMC Event Name, verified row alignment',evidence=event,evidence_status='inferred'))
    if re.search(r'\b(?:monsoon|habagat)\b',event,re.I) and n=='habagat':
        lex.append(dict(token=n,Country=r.Country,Year=r.Year,event_ID=r.event_ID,source='raw IDMC Event Name',evidence=event,evidence_status='inferred'))
lex=pd.DataFrame(lex,columns=['token','Country','Year','event_ID','source','evidence','evidence_status']).drop_duplicates()
save(lex,'event-name-lexicon.csv');tokens=set(zip(lex.Country,lex.token,lex.event_ID))
storms=lex[lex.source.str.contains('named-cyclone',regex=False)]
storm_tokens=set(zip(storms.Country,storms.token,storms.event_ID))
def classify(r):
    n=norm(r.place_name);rawtext=norm(r.original_piece)
    if n==norm(r.Country):return 'country_or_macro','recorded country name; not a Local place','high'
    if re.search(r'\b(province|district|county|prefecture|region|state|department|oblast|regency|municipality|woreda|zone)\b',r.original_piece,re.I):return 'admin_unit','explicit administrative suffix; event-title overlap does not invalidate a place','medium'
    en=norm(r.event_name)
    if n in {'yangtze','marikina river','luzon','mindanao','kanto plain','the esplanade'}:
        return 'physical_feature','physical-feature example in the audit brief; occurrence in the processed data verified, footprint not verified','medium'
    feature=r'(?:river|island|lake|mountain|plain|coast|delta|valley|peninsula|basin)'
    context_feature=bool(n and (re.search(r'\b'+re.escape(n)+r'\s+'+feature+r'\b',en) or re.search(r'\b'+feature+r'\s+(?:of\s+)?'+re.escape(n)+r'\b',en)))
    context_admin=bool(n and re.search(r'\b'+re.escape(n)+r'\s+(?:province|district|county|prefecture|region|state|department|municipality)\b',en))
    if context_feature and not context_admin:
        return 'physical_feature','named feature adjacent to a feature term in the verified raw Event Name; place/feature identity remains for review','low'
    if re.search(r'\b(river|island|islands|lake|mountain|plain|coast|delta|valley|peninsula|basin)\b',rawtext) and n not in ['bega valley']:return 'physical_feature','explicit physical-feature term; event-title overlap retained in lexicon','medium'
    if (r.Country,n,r.event_ID) in tokens:
        if (r.Country,n,r.event_ID) in storm_tokens or r.Country=='United States' or n in ['sendong','parma','habagat','boris']:return 'event_name','hazard-context match in raw event-name lexicon (candidate; review required)','medium'
        return 'unknown','place/event-title ambiguity; lexical overlap alone does not establish non-geographic status','low'
    if not n:return 'unknown','empty after hazard/date removal','low'
    if re.search(r'\b(northern|southern|eastern|western|north eastern|south eastern|north western|south western)\b',n):return 'directional_region','directional wording; legal administrative names require review','low'
    if n in [norm(r.Country),'sahel','caribbean','bay of bengal','south bay of bengal','balkan','southern cone'] or re.search(r'\bsea\b',n):return 'country_or_macro','country/macro/sea wording','medium'
    if re.search(r'\b(river|island|islands|lake|mountain|plain|coast|delta|valley|peninsula|basin)\b',rawtext):return 'physical_feature','explicit physical-feature term','medium'
    if re.search(r'\b(province|district|county|prefecture|region|state|department|oblast|regency|municipality)\b',r.original_piece,re.I):return 'admin_unit','explicit administrative suffix (boundary match still required)','medium'
    return 'unknown','no independent class evidence yet','low'
p[['class','class_rule','class_confidence']]=pd.DataFrame(p.apply(classify,axis=1).tolist(),index=p.index)
p['evidence_status']='inferred';save(p,'parsed-places.csv')
# Repetition and distant-coordinate candidates are diagnostic only: provinces and towns
# legitimately recur. Do not turn these statistics alone into non-place classifications.
from pyproj import Geod
from itertools import combinations
geo=Geod(ellps='WGS84');diagnostics=[]
expanded=p[['event_ID','Country','Year','place_name','master_fids']].copy()
expanded['fid']=expanded.master_fids.astype(str).str.split(';');expanded=expanded.explode('fid')
expanded=expanded[expanded.fid.ne('')];expanded['fid']=expanded.fid.astype(int)
expanded=expanded.merge(m[['fid','lon','lat','Hazard.Type']],on='fid');expanded['token']=expanded.place_name.map(norm)
for key,g in expanded.groupby(['Country','Year','Hazard.Type','token']):
    nrecords=g.event_ID.nunique();valid=g[g.lon.between(-180,180)&g.lat.between(-90,90)].drop_duplicates(['lon','lat'])
    if nrecords<3 and len(valid)<3:continue
    selected=valid if len(valid)<=30 else valid.loc[list(set([valid.lon.idxmin(),valid.lon.idxmax(),valid.lat.idxmin(),valid.lat.idxmax()]))]
    pts=list(zip(selected.lon,selected.lat));spread=max([abs(geo.inv(x,y,xx,yy)[2])/1000 for (x,y),(xx,yy) in combinations(pts,2)],default=0)
    if nrecords>=3 or spread>300:
        diagnostics.append(dict(Country=key[0],Year=key[1],hazard=key[2],token=key[3],records=nrecords,distinct_points=len(valid),observed_pair_spread_km=spread,repeated_candidate=nrecords>=3,distant_candidate=spread>300,source='master points and parent-aware parsed names',evidence_status='inferred',note='Candidate only; repetition/distance does not establish an event name. For >30 points, spread is a lower bound from observed extreme points.'))
save(pd.DataFrame(diagnostics),'event-name-candidate-diagnostics.csv')
print('CLASSIFICATION',p['class'].value_counts().to_dict(),'raw joins verified',int(ok.sum()),'of',len(ok),flush=True)
