# Third geocoding pass (proposed audit).
# Purpose: Validate every original coordinate against cached country/admin boundaries.
# Inputs: Audit snapshots, cached boundaries and read-only analysis/prior-pass inputs.
# Outputs: Audit-folder location audit and coordinate/priority diagnostics only.
# All corrections remain proposals; protected inputs and models are unchanged.
"""Validate every master coordinate against cached administrative polygons.
Inputs are read-only. All outputs in audit folder; geometric tests are distinct from inference.
Distances use ellipsoidal distance to nearest lon/lat polygon point (approximation near long edges).
"""
from pathlib import Path
import os
_AUDIT_DIR = Path(__file__).resolve().parent
exec(compile((_AUDIT_DIR / 'audit-common.py').read_text(),
             str(_AUDIT_DIR / 'audit-common.py'), 'exec'))
import numpy as np,math,geopandas as gpd,pycountry
from functools import lru_cache
from shapely.geometry import Point,shape
from shapely import STRtree,make_valid
from shapely.ops import nearest_points,unary_union
from pyproj import Geod
from rapidfuzz import fuzz,process
from scipy.spatial import cKDTree
import pyreadr
G=Geod(ellps='WGS84');BD=CACHE/'boundaries'
m=read('master-snapshot.csv');p=read('parsed-places.csv');pa=read('parse-audit.csv')
previous=pd.read_csv(ROOT/'data/geocoding/geocode-final.csv',keep_default_na=False).set_index('fid').to_dict('index')
cc=pd.read_csv(DATA/'outputs/analysis-sample/geocode-country-check.csv').set_index('fid').iso3.to_dict()
fr=pd.read_csv(DATA/'audit/split-location-fragments.csv');fr=fr.rename(columns={'row_id':'fid'})
frag=fr.set_index('fid').dist_head.to_dict()
producer_positions=pa.set_index('fid').old_piece_index.to_dict()
par={}
for _,r in p.iterrows():
    for fid in str(r.master_fids).split(';'):
        if fid:par.setdefault(int(fid),[]).append(r.to_dict())
ne=gpd.read_file('zip://'+str(BD/'ne_10m_admin_0_countries.zip'))
ne['iso']=np.where(ne.ISO_A3_EH!='-99',ne.ISO_A3_EH,ne.ADM0_A3)
countries={k:unary_union([make_valid(g) for g in v.geometry]) for k,v in ne.groupby('iso')}
land_polygons=list(countries.values());land_tree=STRtree(land_polygons)
def dist(pt,poly):
    if poly.covers(pt):return 0.0
    a,b=nearest_points(pt,poly);return abs(G.inv(a.x,a.y,b.x,b.y)[2])/1000
@lru_cache(maxsize=100000)
def country_test(lon,lat,iso):
    if not np.isfinite(lon+lat) or abs(lon)>180 or abs(lat)>90:return False,float('nan'),float('nan')
    pt=Point(lon,lat);poly=countries.get(iso)
    d=dist(pt,poly) if poly is not None else float('nan')
    sea=dist(pt,land_polygons[land_tree.nearest(pt)])
    return bool(d==0 or (d<=50 and sea>0)),d,sea
class Boundaries:
    def __init__(self,iso):
        self.rows=[];self.sources=[]
        for level in [1,2]:
            path=BD/(iso+'-ADM'+str(level)+'-simplified.geojson')
            if not path.exists():path=BD/(iso+'-ADM'+str(level)+'-gadm.geojson')
            if not path.exists():continue
            self.sources.append(('GADM 4.1' if '-gadm' in path.name else 'gbOpen simplified')+' ADM'+str(level))
            try:
                data=json.loads(path.read_bytes())
                for f in data['features']:
                    name=readable_name(f['properties'].get('shapeName',''));geom=make_valid(shape(f['geometry']))
                    self.rows.append(dict(name=name,norm=norm(name),level=level,geometry=geom,id=f['properties'].get('shapeID','')))
            except Exception as e:print('Boundary failed',iso,level,str(e),flush=True)
        self.geoms=[r['geometry'] for r in self.rows];self.names=[r['norm'] for r in self.rows]
        self.tree=STRtree(self.geoms)
    @lru_cache(maxsize=50000)
    def test(self,name,parent,lon,lat):
        base=dict(name_match_here='',name_ratio_here='',best_match_unit='',best_match_score='',dist_to_best_match_km='',outside_parent='',parent_match_score='',parent_test='not_applicable' if not parent else 'unresolved',admin_level='',precision_level='unclear',here_adm1='',here_adm2='',boundary_test='unavailable',boundary_source='; '.join(self.sources))
        if not self.rows or abs(lon)>180 or abs(lat)>90:return base
        pt=Point(lon,lat);here=list(self.tree.query(pt,predicate='intersects'))
        for lv in [1,2]:base['here_adm'+str(lv)]='; '.join(self.rows[i]['name'] for i in here if self.rows[i]['level']==lv)
        nm=norm(name);hits=process.extract(nm,self.names,scorer=fuzz.token_set_ratio,limit=5) if nm else []
        if not hits:return base
        # Ties prefer the unit containing the point; otherwise nearest matching polygon.
        top=hits[0][1];best=min([v for v in hits if v[1]>=top-0.01],key=lambda v:dist(pt,self.geoms[v[2]]))
        score,idx=best[1],best[2];unit=self.rows[idx]
        hs=max([fuzz.token_set_ratio(nm,self.names[i]) for i in here],default=0)
        base.update(name_match_here=hs,name_ratio_here=max([fuzz.ratio(nm,self.names[i]) for i in here],default=0),best_match_unit=unit['name'],best_match_score=score,dist_to_best_match_km=dist(pt,unit['geometry']),boundary_test='tested')
        if parent:
            phits=process.extract(norm(parent),self.names,scorer=fuzz.token_set_ratio,limit=5)
            if phits:
                ps=phits[0][1];pn=norm(parent)
                exact=[i for i,n in enumerate(self.names) if n==pn]
                directional=bool(re.search(r'\b(northern|southern|eastern|western|northeastern|northwestern|southeastern|southwestern)\b',pn))
                eligible=exact if exact else ([] if directional else [i for _,s,i in phits if s>=max(90,ps-0.01) and fuzz.ratio(pn,self.names[i])>=80])
                base['parent_match_score']=ps
                if eligible:
                    inside=any(self.geoms[i].covers(pt) for i in eligible)
                    edge=min(dist(pt,self.geoms[i].boundary) for i in eligible)
                    base.update(outside_parent=not inside,parent_test=('unresolved' if edge<1 else ('pass' if inside else 'fail')))
        if score>=90 and base['dist_to_best_match_km']==0 and fuzz.ratio(nm,unit['norm'])>=80:
            base['admin_level']=unit['level']
            centroid=unit['geometry'].centroid;label=unit['geometry'].representative_point()
            cd=min(abs(G.inv(lon,lat,q.x,q.y)[2])/1000 for q in [centroid,label])
            base['precision_level']='adm'+str(unit['level'])+'_centroid' if cd<=15 else 'unclear'
        return base
@lru_cache(maxsize=4)
def get_boundaries(iso):return Boundaries(iso)
if __name__=='__main__':
    local=next(iter(pyreadr.read_r(str(DATA/'outputs/analysis-sample/local-events.rds')).values()))
    local=local[local.in_core==True].copy()
    ld=local.set_index('event_ID').to_dict('index')
    save(local[['event_ID','displacement','in_core','rec_same_365_100']],'analysis-events-audit-input.csv')
    final=pd.read_csv(DATA/'outputs/analysis-sample/final-locations.csv.gz')
    rec=set(local.loc[local.rec_same_365_100>0,'event_ID']);fl=final[final.event_ID.isin(rec)&final.lon.between(-180,180)&final.lat.between(-90,90)]
    def xyz(lon,lat):
        lo,la=np.radians(lon),np.radians(lat);return np.column_stack([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])
    tree=cKDTree(xyz(fl.lon.to_numpy(),fl.lat.to_numpy()))
    near=tree.query(xyz(m.lon.clip(-180,180).to_numpy(),m.lat.clip(-90,90).to_numpy()))[0]<=2*np.sin(100/(2*6371.0088))
    coords=m.assign(lon_round=m.lon.round(3),lat_round=m.lat.round(3))
    pointcounts=coords.groupby(['lon_round','lat_round']).event_ID.nunique().to_dict()
    dup=coords.groupby(['event_ID','lon','lat']).Location.transform('nunique')>1
    rows=[]
    for country_name,group in m.groupby('Country',sort=False):
        iso=cc.get(int(group.iloc[0].fid),'');bound=get_boundaries(iso)
        for mi,r in group.iterrows():
            fid=int(r.fid);prs=par.get(fid,[]);pr=prs[0] if prs else dict(place_name=r.Location,parent_context='',**{'class':'unknown','class_rule':'unparsed','class_confidence':'low'})
            bt=bound.test(pr['place_name'],pr['parent_context'],r.lon,r.lat)
            cp,cd,sea=country_test(r.lon,r.lat,iso)
            swap=country_test(r.lat,r.lon,iso)[0] if not cp else False
            cl=pr['class'];rule=pr['class_rule'];precision=bt['precision_level']
            if (cl in ['unknown','directional_region'] or (cl=='event_name' and bt['admin_level']==1)) and bt['best_match_score']!='' and bt['best_match_score']>=90 and bt['dist_to_best_match_km']==0 and bt['name_ratio_here']>=80:cl='admin_unit';rule='administrative name score >=90 and polygon contains point'
            if cl=='physical_feature':precision='feature'
            count=pointcounts.get((round(r.lon,3),round(r.lat,3)),0)
            prev=previous.get(fid,{})
            issue='ok'
            if bt['boundary_test']=='unavailable' or cl=='unknown' or (cl=='admin_unit' and (bt['name_match_here']=='' or bt['name_match_here']<90 or bt['name_ratio_here']<80)):issue='unresolved'
            if bt['best_match_score']!='' and bt['best_match_score']>=90 and bt['name_match_here']<70 and bt['dist_to_best_match_km']>50:issue='homonym'
            if bt['parent_test']=='fail':issue='outside_parent'
            if bt['parent_test']=='unresolved' and pr['parent_context'] and issue=='ok':issue='unresolved'
            if precision=='adm1_centroid' and issue=='ok':issue='coarse_adm1'
            if cl=='physical_feature':issue='feature'
            if cl=='directional_region':issue='regional'
            if cl=='country_or_macro':issue='regional' if r['Geolocation.Type']=='Local' else 'ok'
            if cl=='event_name':issue='event_name'
            if sea>5:issue='sea'
            if not cp:issue=('swapped' if swap else 'outside_country') if np.isfinite(cd) else 'unresolved'
            if abs(r.lon)>180 or abs(r.lat)>90:issue='invalid_coordinate'
            far=frag.get(fid,0)>300
            if far and issue in ['ok','coarse_adm1','unresolved']:issue='far_fragment'
            # Previously resolved/dropped locations stay in the audit but are not proposed again.
            if prev and prev.get('status')!='unresolved':issue='previous_pass'
            analysis=ld.get(int(r.event_ID));dis=analysis['displacement'] if analysis else 0
            rows.append(dict(**r.to_dict(),producer_piece_index=producer_positions.get(fid,''),place_name=pr['place_name'],parent_context=pr['parent_context'],parsed_place_count=len(prs),**{'class':cl},class_rule=rule,class_confidence=pr['class_confidence'],**bt,country_pass=cp,country_test_status=('pass' if cp else ('fail' if np.isfinite(cd) else 'unavailable')),country_distance_km=cd,sea_distance_km=sea,swapped_candidate=swap,invalid_coordinate=(abs(r.lon)>180 or abs(r.lat)>90),spelling_variant_candidate=(bt['best_match_score']!='' and 75<=bt['best_match_score']<100 and bt['name_match_here']>=75),shared_point_records=count,hotspot=count>=5,identical_coordinate_different_names=bool(dup.iloc[mi]),fragment_dist_head_km=frag.get(fid,''),far_fragment=far,previous_status=prev.get('status',''),issue=issue,evidence_status='verified' if issue in ['ok','coarse_adm1'] and cp else 'unresolved',analysis_event=bool(analysis),analysis_displacement=dis,priority=(math.log1p(dis) if analysis else 0),near_recurrence_100km=bool(near[mi])))
        save(pd.DataFrame(rows),'location-audit.csv')
        print('validated',country_name,len(rows),flush=True)
    a=pd.DataFrame(rows)
    # Adjacent-piece comparison, with a conservative >=20-point improvement threshold.
    for eid,g in a.groupby('event_ID'):
        if len(g)<2:continue
        iso=cc.get(int(g.iloc[0].fid),'');b=get_boundaries(iso)
        for idx,r in g.iterrows():
            if r.issue=='previous_pass' or r['class']=='event_name' or r.best_match_score=='':continue
            others=g[g.producer_piece_index.between(r.producer_piece_index-1,r.producer_piece_index+1)&(g.fid!=r.fid)]
            for _,s in others.iterrows():
                score=b.test(s.place_name,s.parent_context,r.lon,r.lat)['name_match_here']
                if score!='' and score>=90 and score-float(r.name_match_here)>=20:
                    a.loc[idx,'shifted_pair_candidate']=True
                    if r.issue not in ['outside_country','invalid_coordinate']:a.loc[idx,'issue']='shifted_pair'
    save(a.sort_values('fid'),'location-audit.csv')
    print('VALIDATION COMPLETE',len(a),a.issue.value_counts().to_dict(),flush=True)
