"""Offline country worker; each invocation writes its assigned shard files only."""
from pathlib import Path
import runpy,sys,json,re,datetime,math
import pandas as pd
from rapidfuzz import fuzz
R=Path(__file__).resolve().parent
v=runpy.run_path(str(R/'runtime.py'))
globals().update({k:v[k] for k in ['ROOT','OUT','OLD','CACHE','OLD_CACHE','read','save','group','decided','now']})
bv=runpy.run_path(str(R/'08_validate-coordinates.py'),run_name='country_independent_boundary_reference')
norm=bv['norm'];G=bv['G'];getb=bv['get_boundaries'];ct=bv['country_test']
master=read(OLD/'master-snapshot.csv');master=master.set_index('fid',drop=False)
audit=read(OLD/'location-audit.csv');audit=audit.set_index('fid',drop=False)
cc=read(ROOT/'data/geocoding/geocode-final.csv')
ccmap=read(v['DATA']/'outputs/analysis-sample/geocode-country-check.csv').set_index('fid').iso3.to_dict()
prior=read(OLD/'proposed-corrections.csv');prior_verified=set(prior.loc[(prior.evidence_status=='verified')&prior.lat_new.astype(str).ne(''),'fid'])
rawnames=read(OLD/'raw-name-alignment.csv').set_index('event_ID').event_name.to_dict()
cache={}
for line in (OLD_CACHE/'nominatim-cache.jsonl').open():
 e=json.loads(line);cache[e['key']]=e
boundaryurl='https://www.geoboundaries.org/api/current/gbOpen/ALL/ADM1/ ; https://www.geoboundaries.org/api/current/gbOpen/ALL/ADM2/'
retrieved='2026-10-29 (cached reference; independently tested 2026-10-30)'

def check_location(r):
 fid=int(r['fid']);a=audit.loc[fid];iso=ccmap.get(fid,'');b=getb(iso)
 name=a.place_name;parent=a.parent_context;lon=float(r.get('lon',a.lon));lat=float(r.get('lat',a.lat))
 bt=b.test(name,parent,lon,lat);country,country_distance,_=ct(lon,lat,iso)
 exact=[i for i,x in enumerate(b.rows) if x['norm'] and x['norm']==norm(name)]
 inside=[i for i in exact if b.rows[i]['geometry'].covers(bv['Point'](lon,lat))]
 parentok=not parent or bt['parent_test']=='pass'
 result=dict(fid=fid,event_ID=int(a.event_ID),Country=a.Country,place_name=name,parent_context=parent,lat_old=lat,lon_old=lon,lat_new='',lon_new='',action='unresolved',review_outcome='unresolved',precision='unknown',evidence_status='unresolved',source=boundaryurl,retrieved_at=retrieved,reason='No exact named administrative unit independently verified at this point; settlement/feature role requires source review.',country_pass=country,parent_test=bt['parent_test'],unit_pass=False,query=', '.join(x for x in [str(name),str(parent),str(a.Country)] if x),idmc_lat='',idmc_lon='',idmc_accuracy='')
 if int(a.parsed_place_count)!=1:
  result['reason']='Multiple parsed places map to this fid; no single-place coordinate validation or move accepted.'
  return result
 raw_text=str(rawnames.get(int(a.event_ID),''))
 event_clue=bool(re.search(r'(?:typhoon|cyclone|tropical storm|hurricane)\s+[\"\']?'+re.escape(str(name))+r'\b',raw_text,re.I) or re.search(r'\b'+re.escape(str(name))+r'\s+(?:fire|complex)\b',raw_text,re.I))
 if event_clue and a['class']=='event_name':
  result.update(action='drop',review_outcome='not_a_place',evidence_status='inferred',reason='Raw IDMC title explicitly uses token as a named hazard; infer non-place role. No local point proposed; record reclassification requires full sibling review.',source='https://www.internal-displacement.org/database/displacement-data/',retrieved_at='supplied source workbook; read 2026-10-30')
  return result
 if inside and country and parentok:
  level=min(b.rows[i]['level'] for i in inside)
  result.update(action='keep',review_outcome='correct_coarse',precision='adm'+str(level),evidence_status='verified',unit_pass=True,reason='Exact normalised administrative name contains original point; parent and country tests pass. Administrative representation supported; event footprint and settlement precision not established.')
 elif not country and math.isfinite(country_distance) and country_distance>50:
  result.update(review_outcome='wrong_country',evidence_status='verified',reason='Original point fails independent Natural Earth country/coast test; a corrected country or point still requires evidence.')
 elif exact and min(bv['dist'](bv['Point'](lon,lat),b.rows[i]['geometry']) for i in exact)>50:
  result.update(review_outcome='wrong_place',evidence_status='inferred',reason='Every exact same-name administrative polygon is over 50 km away; locality versus administrative-unit interpretation still needs source review.')
 # Independently evaluate cached administrative candidates; no requests are sent here.
 import pycountry
 co=pycountry.countries.get(alpha_3=iso)
 if co and result['action']!='keep' and len(exact)==1:
  params=dict(q=result['query'],format='jsonv2',addressdetails=1,countrycodes=co.alpha_2.lower(),limit=5)
  entry=cache.get(json.dumps(params,sort_keys=True),{})
  for c in entry.get('response',[]):
   if c.get('category',c.get('class'))!='boundary' or c.get('type')!='administrative':continue
   x,y=float(c['lon']),float(c['lat']);pt=bv['Point'](x,y)
   cb=b.test(name,parent,x,y)
   if not b.rows[exact[0]]['geometry'].covers(pt) or not ct(x,y,iso)[0] or (parent and cb['parent_test']!='pass'):continue
   # Candidate name must independently match named unit, not only a broad address field.
   if fuzz.ratio(norm(name),norm(c.get('name','')))<90:continue
   result.update(action='move',lat_new=y,lon_new=x,evidence_status='verified',unit_pass=True,country_pass=True,parent_test=cb['parent_test'],source=entry['url']+' ; '+boundaryurl,retrieved_at=entry['timestamp'],reason='Cached Nominatim administrative candidate matches unique exact named polygon; independent unit containment, parent and country tests pass. Proposal only.')
   break
 # Name/unit validation alone does not establish the event's affected area.
 result['affected_area_check_required']=(result['action']!='keep' or a['class'] in ['unknown','event_name','physical_feature'] or bool(parent))
 result['affected_area_status']='pending_google_computer_check' if result['affected_area_check_required'] else 'not_required_by_initial_screen'
 result['affected_area_search_query']=' '.join(str(x) for x in [name,parent,a.Country,r.get('date',a['Event.Date..Start.']),r.get('hazard',a['Hazard.Type']),a.get('Hazard.Sub.Type','')] if str(x))
 result['affected_area_method']='See affected-area-verification.md; Google plus computer use and source inspection'
 return result

permutation_cache={}
def complete_permutation(eid):
 if eid in permutation_cache:return permutation_cache[eid]
 rows=audit[audit.event_ID==eid]
 result={}
 # A full permutation cannot be certified when source pieces were dropped or fids decided.
 _,dec=decided()
 if len(rows)<2 or rows.fid.isin(dec).any() or not rows.parsed_place_count.eq(1).all() or not rows.location_count.eq(len(rows)).all():
  permutation_cache[eid]=result;return result
 matches={}
 for _,name_row in rows.iterrows():
  b=getb(ccmap.get(int(name_row.fid),''));iso=ccmap.get(int(name_row.fid),'')
  exact=[x for x in b.rows if x['norm'] and x['norm']==norm(name_row.place_name)]
  if len(exact)!=1:permutation_cache[eid]=result;return result
  good=[]
  for _,point_row in rows.iterrows():
   x,y=float(point_row.lon),float(point_row.lat)
   if not exact[0]['geometry'].covers(bv['Point'](x,y)) or not ct(x,y,iso)[0]:continue
   bt=b.test(name_row.place_name,name_row.parent_context,x,y)
   if name_row.parent_context and bt['parent_test']!='pass':continue
   good.append(int(point_row.fid))
  if len(good)!=1:permutation_cache[eid]=result;return result
  matches[int(name_row.fid)]=good[0]
 if len(set(matches.values()))==len(rows):
  for fid,pointfid in matches.items():
   pr=rows[rows.fid==pointfid].iloc[0]
   result[fid]=dict(point_fid=pointfid,lat=float(pr.lat),lon=float(pr.lon),pieces_verified=len(rows))
 permutation_cache[eid]=result;return result

def date_rows(country_group):
 seeds=read(OUT/'inputs/date-review-events.csv');mega=read(OUT/'inputs/megaevent-locations.csv')
 countries=master.drop_duplicates('event_ID').set_index('event_ID')
 scope=set(seeds.loc[seeds.band_at_risk.astype(str).str.lower().eq('true'),'event_ID'])|set(mega.event_ID)
 explicit={}
 for eid,text in rawnames.items():
  ds=[]
  tokens=re.findall(r'(?<!\d)(?:\d{4}-\d{1,2}-\d{1,2}|\d{1,2}[-/]\d{1,2}[-/]\d{4})(?!\d)',str(text))
  for token in tokens:
   if re.match(r'^\d{4}-',token):formats=['%Y-%m-%d']
   else:
    sep='/' if '/' in token else '-'
    formats=['%d'+sep+'%m'+sep+'%Y','%m'+sep+'%d'+sep+'%Y']
   for fmt in formats:
    try:ds.append(datetime.datetime.strptime(token,fmt).date().isoformat())
    except ValueError:pass
  if ds:explicit[int(eid)]=sorted(set(ds));scope.add(int(eid))
 rows=[]
 for eid in sorted(scope):
  if eid not in countries.index:continue
  a=countries.loc[eid]
  if group(a.Country,a.get('World.Region',''))!=country_group:continue
  old=str(a['Event.Date..Start.'])[:10];ds=explicit.get(eid,[])
  rows.append(dict(event_ID=eid,Country=a.Country,our_date=old,idmc_event_start_date='',idmc_displacement_start_date='',event_name_date=';'.join(ds),official_date='',official_source='',proposed_date='',precision='day' if len(ds)==1 else 'unknown',evidence_status='inferred' if len(ds)==1 else 'unresolved',source='https://www.internal-displacement.org/database/displacement-data/',retrieved_at='source workbook previously supplied; audited 2026-10-30',raw_event_name=rawnames.get(eid,''),event_name_date_disagrees=bool(ds and old not in ds),reason=('Single explicit calendar date in raw IDMC title; this verifies title granularity, not actual occurrence/impact date. No change proposed pending IDMC/official corroboration.' if len(ds)==1 else 'No unambiguous explicit calendar date (both valid day/month orderings retained when ambiguous); precision is not inferred from first-of-month/year. Await IDMC matched accuracy/official impact date.'),megaevent_or_neighbour=eid in set(mega.event_ID)))
 return pd.DataFrame(rows)

def main(country_group,agent,streams='all'):
 _,dec=decided();dec=set(dec)
 for stream,filename in [('w3a','megaevent-locations'),('w1',None),('w3b','suspect-name-coordinate')]:
  if streams not in ['all',stream]:continue
  if stream=='w1':
   d=audit[audit.issue.isin(['shifted_pair','outside_parent','homonym','far_fragment','outside_country','event_name','sea'])&~audit.fid.isin(prior_verified)].copy()
   d=d[d.apply(lambda r:group(r.Country,r.get('World.Region',''))==country_group,axis=1)].sort_values(['analysis_event','priority'],ascending=False)
  else:d=read(OUT/'worklists'/f'{filename}-{country_group}.csv')
  rows=[]
  for _,r in d.iterrows():
   if int(r.fid) in dec:
    z=dict(fid=int(r.fid),event_ID=int(r.event_ID),action='excluded_live_approval',review_outcome='unresolved',evidence_status='unresolved',reason='User has decided this fid; no re-examination performed.',source='',retrieved_at=now(),lat_new='',lon_new='')
   else:
    z=check_location(r)
    if stream=='w1' and audit.loc[int(r.fid),'issue']=='shifted_pair':
     perm=complete_permutation(int(r.event_ID));piece=perm.get(int(r.fid))
     z['permutation_status']='unique_full_record_verified' if piece else 'unresolved_no_unique_full_record_permutation'
     if piece and piece['point_fid']!=int(r.fid):
      z.update(action='move',lat_new=piece['lat'],lon_new=piece['lon'],evidence_status='verified',unit_pass=True,country_pass=True,parent_test='pass' if z['parent_context'] else 'not_applicable',source=boundaryurl,retrieved_at=retrieved,reason='Unique complete record permutation verified: all '+str(piece['pieces_verified'])+' pieces independently pass unit/parent/country tests; use original coordinate from fid '+str(piece['point_fid'])+'.',permutation_source_fid=piece['point_fid'])
   for k in ['mega_event_ID','role','displacement','suspect_reason','pattern']:
    if k in r:z[k]=r[k]
   z.update(workstream=stream,country_group=country_group,reviewer=agent)
   rows.append(z)
  save(pd.DataFrame(rows),OUT/'shards'/f'{stream}-{country_group}-{agent}.csv')
  print(stream,country_group,len(rows),pd.DataFrame(rows).action.value_counts().to_dict() if rows else {},flush=True)
 if streams in ['all','w2']:
  d=date_rows(country_group);save(d,OUT/'shards'/f'w2-{country_group}-{agent}.csv');print('w2',country_group,len(d),flush=True)
if __name__=='__main__':
 main(sys.argv[1],sys.argv[2],sys.argv[3] if len(sys.argv)>3 else 'all')
