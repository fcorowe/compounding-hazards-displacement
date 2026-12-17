# Third geocoding pass (proposed audit).
# Purpose: Evaluate cached candidates and produce review-only correction proposals.
# Inputs: Audit location checks, cached responses, authoritative sources and prior decisions.
# Outputs: Audit-folder proposals, review/pending queues and authorised response caches only.
# All corrections remain proposals; protected inputs and models are unchanged.
"""Evaluate cached candidates and produce review-only correction proposals.
Inputs: location audit, cached full Nominatim responses. Outputs only audit folder.
Never changes master data, prior corrections, analysis outputs or models.
"""
from pathlib import Path
import os
_AUDIT_DIR = Path(__file__).resolve().parent
exec(compile((_AUDIT_DIR / 'audit-common.py').read_text(),
             str(_AUDIT_DIR / 'audit-common.py'), 'exec'))
import runpy,pycountry,math,subprocess,sys,os
refresh=OUT/'refresh-required.flag'
if refresh.exists():
    print('Refreshing complete coordinate audit with final rules and available GADM fallbacks',flush=True)
    subprocess.run([sys.executable,str(CODE/'08_validate-coordinates.py')],check=True)
    gd=OUT/'gadm-input-checksum-before.csv'
    if gd.exists():
        initial=read('input-checksums-before.csv');extra=pd.read_csv(gd)
        save(pd.concat([initial,extra]).drop_duplicates('path'),'input-checksums-before.csv')
    refresh.unlink()

from rapidfuzz import fuzz
v=runpy.run_path(str(CODE/'08_validate-coordinates.py'))
a=read('location-audit.csv');cache={}
cp=CACHE/'nominatim-cache.jsonl'
if cp.exists():
    cache_text=cp.read_text()
    cache_lines=cache_text.splitlines()
    if cache_text and not cache_text.endswith('\n'):cache_lines=cache_lines[:-1]
    for line in cache_lines:
        r=json.loads(line);cache[r['key']]=r
cc=pd.read_csv(DATA/'outputs/analysis-sample/geocode-country-check.csv').set_index('fid').iso3.to_dict()
previous_all=pd.read_csv(ROOT/'data/geocoding/geocode-final.csv',keep_default_na=False).set_index('fid').to_dict('index')
previous={fid:r for fid,r in previous_all.items() if r['status']!='unresolved'}
authorities=json.loads((OUT/'authoritative-event-sources.json').read_text())
date_review=OUT/'source-date-review.csv'
date_review_fids=set(pd.read_csv(date_review).fid) if date_review.exists() else set()
manual_path=OUT/'manual-review-decisions.json'
manual={int(x['fid']):x for x in json.loads(manual_path.read_text())} if manual_path.exists() else {}
parsed_events=read('parsed-places.csv')
parsed_event_fids={int(i) for x in parsed_events.loc[parsed_events['class']=='event_name','master_fids'] for i in str(x).split(';') if i}
proposals=[];pending=[]
for _,r in a.iterrows():
    if r.issue in ['ok','coarse_adm1'] and not r.far_fragment and r['class']!='event_name' and int(r.fid) not in parsed_event_fids:continue
    fid=int(r.fid);iso=cc.get(fid,'');co=pycountry.countries.get(alpha_3=iso)
    q=', '.join(str(x) for x in [r.place_name,r.parent_context,r.Country] if x!='')
    row=dict(fid=fid,action='geocode',query=q,country_override='',note='Review-only proposal; original input unchanged.',lat_new='',lon_new='',admin_level='',issue=r.issue,evidence='',source='rule',confidence='low',needs_review=True,evidence_status='unresolved',event_ID=r.event_ID,Country=r.Country,Location=r.Location,place_name=r.place_name,parent_context=r.parent_context,analysis_event=r.analysis_event,analysis_displacement=r.analysis_displacement,priority=r.priority,far_fragment=r.far_fragment,near_recurrence_100km=r.near_recurrence_100km,osm_type='',osm_class='',place_rank='',osm_id='',candidate_country_pass='',candidate_parent_test='',candidate_name_score='')
    if fid in previous:
        old=previous[fid];row.update(action='keep',note='Retain the existing geocoding decision. No duplicate correction proposed.',evidence='Existing geocode-final.csv: '+str(old['status'])+'; '+str(old['source']),source='rule: existing geocoding decision',evidence_status='verified',confidence='high',needs_review=(str(old.get('review','')).upper()=='TRUE'))
        if str(old.get('review','')).upper()=='TRUE':row.update(confidence='medium',evidence_status='inferred',needs_review=True)
        if old['status']=='river':row.update(confidence='low',evidence_status='unresolved',needs_review=True,note='Prior river disposition remains pending footprint review; see existing geocode-river-expansion.csv. No duplicate correction proposed.')
        if r['class']=='event_name':row.update(needs_review=True,evidence_status='unresolved',confidence='low',note='Existing geocoding decision retained. Event-name classification requires review. No new coordinate proposed.')
    elif fid in parsed_event_fids and r['class']!='event_name':
        row.update(action='keep',note='Parsed event-name candidate also matches an administrative unit. Retain the original point pending source entity-role review; no coordinate proposed.',evidence='Parsed raw-title event-name candidate and independent administrative-name match conflict.',evidence_status='unresolved',confidence='low',needs_review=True)
        pending.append(dict(fid=fid,query=q,lookup_type='entity_role_review',reason='Event-name versus administrative-unit role requires source review'))
    elif r.precision_level=='adm1_centroid':
        row.update(action='keep',note='ADM1 centroid precision recorded; coordinate unchanged as required. Other flags remain for review.',evidence='Name/polygon/centroid screening in location-audit.csv',evidence_status='inferred')
    elif r['class']=='country_or_macro' and r['Geolocation.Type']!='Local':
        row.update(action='keep',note='Already non-local country/macro record; no finer point proposed.',evidence='Master Geolocation.Type and country/macro wording',evidence_status='inferred')
    elif r['class']=='event_name':
        row.update(action='drop',note='Event-name candidate inferred from raw hazard context. No independently verified affected administrative unit; propose dropping this place, subject to review. If all places would be lost, review Regional/Countrywide record classification.',evidence='See event-name-lexicon.csv and parsed-places.csv for raw event text and parent context.',evidence_status='unresolved',source='rule: event-name review')
        pending.append(dict(fid=fid,query=r.place_name+', '+str(r.Year)+', '+r.Country,lookup_type='authoritative_event_extent',reason='Authoritative incident footprint not verified; do not invent coordinate'))
        siblings=a[(a.event_ID==r.event_ID)&(a.fid!=fid)&a.issue.isin(['ok','coarse_adm1'])&a['class'].isin(['admin_unit','settlement'])]
        if r.parent_context:
            row.update(action='replace',query=r.parent_context+', '+r.Country,note='Use parsed parent area as a review-only replacement candidate. Its footprint/precision is not verified; no point or displacement allocation proposed.',evidence='Processed IDMC Location parent context, corroborated by span mapping in parsed-places.csv',evidence_status='inferred')
        elif len(siblings):
            row.update(action='drop',note='Remove this non-place token only; the record retains these validated other places: '+'; '.join(siblings.place_name.astype(str).unique())+'. Do not redistribute the original allocated displacement.',evidence='Other master fids pass current country/name screening; see location-audit.csv',evidence_status='inferred')
        else:
            row.update(action='reclassify_record',proposed_geolocation_type='Countrywide',note='No validated local place remains after excluding event-name candidates. Propose Countrywide pending better official extent evidence; no point or deletion applied.',evidence='Country is known; source event-name token does not establish a local footprint.',evidence_status='inferred')

    elif r['class']=='directional_region' and r['Geolocation.Type']!='Local':
        row.update(action='keep',note='Already non-local directional region; precision retained and no point proposed.',evidence='Master Geolocation.Type plus directional wording',evidence_status='inferred')
    elif r['class']=='directional_region':
        row.update(action='reclassify_record',proposed_geolocation_type='Regional',note='Propose Regional; inspect all other places before any record-level reclassification.',evidence='Directional wording; administrative-name exceptions need review.',evidence_status='inferred')
    elif r['class']=='country_or_macro' and r['Geolocation.Type']=='Local':
        siblings=a[(a.event_ID==r.event_ID)&(a.fid!=fid)&a.issue.isin(['ok','coarse_adm1'])&a['class'].isin(['admin_unit','settlement'])]
        if len(siblings):
            row.update(action='drop',note='Drop country/macro token as a Local place; retain other validated local places. No record reclassification or allocation change applied.',evidence='Other fids of this event pass current country/name screening.',evidence_status='inferred')
        else:
            kind='Countrywide' if norm(r.place_name)==norm(r.Country) else 'Regional'
            row.update(action='reclassify_record',proposed_geolocation_type=kind,note='No validated local place remains after excluding this country/macro token; proposed record type requires review.',evidence='Country/macro wording and no currently validated sibling place.',evidence_status='inferred')
    elif r['class']=='physical_feature':
        row.update(action='keep',note='Feature treatment unresolved: rivers require sourced riparian units; other features require polygon-size evidence. No coordinate accepted.',evidence='Physical-feature wording only; see previous river-expansion precedent.',evidence_status='unresolved')
        pending.append(dict(fid=fid,query=q,lookup_type='feature_extent',reason='Feature polygon/river riparian units require validation'))
    elif r.parsed_place_count!=1:
        row.update(note='Several parsed places map to one original fid; cannot assign one coordinate without manual alignment review.',evidence='parsed-places.csv spans and fid mapping')
        pending.append(dict(fid=fid,query=q,lookup_type='alignment_review',reason='Ambiguous one-to-many parser mapping'))
    elif co is None:
        row.update(note='Country restriction unavailable; no geocoder request sent.',evidence='ISO3 mapping not convertible to ISO2')
        pending.append(dict(fid=fid,query=q,lookup_type='country_mapping',reason='No supported ISO2 code'))
    else:
        params=dict(q=q,format='jsonv2',addressdetails=1,countrycodes=co.alpha_2.lower(),limit=5)
        entry=cache.get(json.dumps(params,sort_keys=True))
        found=False
        if entry and not entry.get('error'):
            b=v['get_boundaries'](iso)
            candidates=entry['response']
            plausible=[c for c in candidates if c.get('category',c.get('class')) in ['place','boundary'] and fuzz.ratio(norm(r.place_name),norm(c.get('name','')))>=90]
            ambiguous=any(abs(v['G'].inv(float(x['lon']),float(x['lat']),float(y['lon']),float(y['lat']))[2])>50000 for x in plausible for y in plausible) if not r.parent_context else False
            feature_types={'island','islet','archipelago','river','stream','peak','volcano','bay','cape','peninsula'}
            physical=[c for c in candidates if c.get('type') in feature_types and fuzz.ratio(norm(r.place_name),norm(c.get('name','')))>=90]
            role_ambiguous=r['class']=='unknown' and bool(physical) and bool(plausible)
            levels={c.get('place_rank') for c in plausible if c.get('category',c.get('class'))=='boundary' and c.get('type')=='administrative'}
            role_ambiguous=role_ambiguous or (r['class']=='unknown' and not r.parent_context and len(levels)>1)
            if role_ambiguous:
                row.update(action='keep',note='Retain unchanged pending entity-role review: the same name matches a physical feature/populated place or different administrative levels. No coordinate chosen.',evidence='Cached Nominatim response contains matching entities with unresolved feature/administrative-level roles.',source='nominatim',evidence_status='unresolved',confidence='low',needs_review=True)
                pending.append(dict(fid=fid,query=q,lookup_type='entity_role_review',reason='Physical-feature/populated-place or administrative-level role unresolved; do not select a point by rank alone'))
                found=True

            for candidate in ([] if ambiguous or role_ambiguous else candidates):
                lon=float(candidate['lon']);lat=float(candidate['lat'])
                country_pass=v['country_test'](lon,lat,iso)[0]
                bt=b.test(r.place_name,r.parent_context,lon,lat)
                returned=[candidate.get('name','')]+list(candidate.get('address',{}).values())
                returned_score=max([fuzz.ratio(norm(r.place_name),norm(x)) for x in returned],default=0)
                boundary_score=float(bt['name_match_here']) if candidate.get('category',candidate.get('class'))=='boundary' and candidate.get('type')=='administrative' and bt['name_match_here']!='' and bt['name_ratio_here']>=80 else 0
                ns=max(returned_score,boundary_score)
                parent_ok=bt['parent_test']=='pass' if r.parent_context else True
                populated={'city','town','village','hamlet','isolated_dwelling','suburb','quarter','neighbourhood','borough'}
                allowed=(candidate.get('category',candidate.get('class'))=='boundary' and candidate.get('type')=='administrative') or (candidate.get('category',candidate.get('class'))=='place' and candidate.get('type') in populated)
                if country_pass and parent_ok and allowed and (ns>=90 or (ns>=80 and r.parent_context and bt['parent_test']=='pass')):
                    row.update(action='geocode',lat_new=lat,lon_new=lon,admin_level=bt['admin_level'],evidence='Candidate country test passed; parent test '+bt['parent_test']+'; name score (returned name or containing admin boundary) '+str(round(ns,2))+'; '+entry['url'],source='nominatim',confidence='high',needs_review=True,evidence_status='verified',osm_type=candidate.get('osm_type',''),osm_class=candidate.get('category',candidate.get('class','')),place_rank=candidate.get('place_rank',''),osm_id=candidate.get('osm_id',''),candidate_country_pass=True,candidate_parent_test=bt['parent_test'],candidate_name_score=ns,name_evidence_type=('returned_name' if returned_score>=boundary_score else 'contained_admin_boundary'))
                    # Settlements may validate the original point without suggesting a move.
                    move=abs(v['G'].inv(float(r.lon),float(r.lat),lon,lat)[2])/1000 if abs(r.lon)<=180 else float('inf')
                    if move<=1 and r.country_pass and (not r.parent_context or r.parent_test=='pass'):
                        row.update(action='keep',lat_new='',lon_new='',note='Existing point agrees with verified named candidate within 1 km; no move proposed.')
                        if candidate.get('category',candidate.get('class'))=='place' and r['class']=='unknown':
                            a.loc[a.fid==fid,['class','class_rule','class_confidence','precision_level']]=['settlement','Nominatim populated-place name and original point within 1 km','high','settlement']
                    if candidate.get('category',candidate.get('class'))=='place' and r['class']=='unknown':
                        a.loc[a.fid==fid,['class','class_rule','class_confidence']]=['settlement','Country/parent/name-validated populated-place candidate in Nominatim','high']
                    found=True;break
        if not found:
            reason='No cached query' if not entry else ('Service error: '+entry['error'] if entry.get('error') else 'No candidate passed every required test')
            row['evidence']=reason;pending.append(dict(fid=fid,query=q,lookup_type='nominatim_search',reason=reason))
    if r['class']=='event_name' and fid not in previous:
        source=next((x for x in authorities if x['token']==norm(r.place_name) and x['Country']==r.Country and int(x['Year'])==int(r.Year)),None)
        if source:
            row.update(action='replace',query=source['admin_units']+', '+r.Country,note='Propose these sourced affected administrative units, subject to review; no single point or displacement allocation inferred.',admin_units=source['admin_units'],evidence=source['finding'],source=source['source'],evidence_status='inferred',confidence='medium',needs_review=True)
            if source.get('proposed_record_type'):
                row.update(action='reclassify_record',proposed_geolocation_type=source['proposed_record_type'],note='Official source gives broad affected regions, not a local point. Proposed record reclassification requires review; no data or allocation changed.')
            pending=[x for x in pending if x['fid']!=fid]
            pending.append(dict(fid=fid,query=row['query'],lookup_type='administrative_representation_review',reason='Affected units sourced; geometry and allocation require review, no coordinate proposed'))
    if fid in date_review_fids:
        row.update(source_date_conflict=True,confidence='low',needs_review=True,note=row['note']+' Stored start date is 1 January and conflicts with the named episode timing in the official source; inspect source-date-review.csv before accepting the identity/area match.')
    decision=manual.get(fid)
    if decision:
        row['manual_review_note']=decision['note'];row['manual_review_source']=decision['source']
        if decision.get('withdraw_coordinate'):
            row.update(candidate_lat=row['lat_new'],candidate_lon=row['lon_new'],lat_new='',lon_new='',confidence='low',needs_review=True,evidence_status='unresolved',note=row['note']+' '+decision['note'])
            pending.append(dict(fid=fid,query=decision.get('query',q),lookup_type=decision.get('lookup_type','manual_district_review'),reason=decision['note']))
    if r.far_fragment or r['class']=='event_name' or fid in parsed_event_fids:row['needs_review']=True
    if fid in parsed_event_fids and r['class']!='event_name':
        row['note']+=' Parsed event-name candidate also matches an administrative unit; resolve the source entity role before treating it as a location.'
        row['parsed_event_name_candidate']=True
        row['confidence']='low'
        row['evidence_status']='unresolved'
    proposals.append(row)
pr=pd.DataFrame(proposals)
for _,g in pr.groupby(['query','Country'],dropna=False):
    touched=g[g.analysis_event==True].drop_duplicates('event_ID')
    n=len(touched);d=float(pd.to_numeric(touched.analysis_displacement).sum())
    pr.loc[g.index,'analysis_events_touched']=n
    pr.loc[g.index,'analysis_displacement_affected']=d
    pr.loc[g.index,'priority']=n*math.log1p(d)
    a.loc[a.fid.isin(g.fid),'priority']=n*math.log1p(d)
pr['analysis_events_touched']=pr.analysis_events_touched.astype(int)
pr['sort_issue']=pr.issue.map({'shifted_pair':0,'homonym':1}).fillna(3);pr.loc[pr.far_fragment==True,'sort_issue']=1
pr=pr.sort_values(['sort_issue','priority','near_recurrence_100km'],ascending=[True,False,False]).drop(columns='sort_issue')
save(pr,'proposed-corrections.csv');save(pr[pr.needs_review],'review-queue.csv')
save(pd.DataFrame(pending,columns=['fid','query','lookup_type','reason']),'pending-queries.csv')
save(a,'location-audit.csv')
print('PROPOSALS',len(pr),'coordinate candidates',int((pr.lat_new!='').sum()),'review',int(pr.needs_review.sum()),'pending',len(pending),flush=True)
