"""Calculate inter-rater agreement and design-weighted validation rates."""
from pathlib import Path
exec((Path(__file__).resolve().parent/'runtime.py').read_text())
import argparse,math,numpy as np

SHARDS=OUT/'shards'
GOOD={'correct','correct_coarse'}
WRONG={'wrong_unit_same_parent','wrong_place','wrong_country','not_a_place'}
def yes(v):return str(v).strip().lower()=='true'
def review_packet():
    a=read(SHARDS/'review-a.csv');b=read(SHARDS/'review-b.csv')
    joined=a.merge(b,on=['sample_id','fid','event_ID'],suffixes=('_a','_b'),validate='one_to_one')
    disagreements=joined[joined.review_outcome_a!=joined.review_outcome_b]
    save(disagreements,OUT/'adjudication/packet.csv')
    return joined

def merge_reviews():
    joined=review_packet();sample=read(OUT/'stress-test-sample.csv')
    adjpath=SHARDS/'adjudication.csv'
    adj=read(adjpath) if adjpath.exists() else pd.DataFrame()
    ai=adj.set_index('sample_id').to_dict('index') if len(adj) else {}
    rows=[]
    for r in joined.to_dict('records'):
        same=r['review_outcome_a']==r['review_outcome_b'];ad=ai.get(r['sample_id'])
        if same:
            outcome=r['review_outcome_a'];evidence='verified' if r['evidence_status_a']==r['evidence_status_b']=='verified' else ('unresolved' if outcome=='unresolved' else 'inferred')
            reason='Independent reviewers agree.';status='agreement'
        elif ad:
            outcome=ad.get('adjudicated_outcome',ad.get('review_outcome',ad.get('outcome','unresolved')))
            evidence=ad.get('evidence_status','unresolved');reason=ad.get('reason',ad.get('adjudication_reason',''));status='adjudicated'
        else:outcome='unresolved';evidence='unresolved';reason='Disagreement awaits third-agent adjudication.';status='pending'
        r.update(review_outcome=outcome,evidence_status=evidence,adjudication_status=status,adjudication_reason=reason,adjudication_source=ad.get('sourceURL',ad.get('source',ad.get('source_url',''))) if ad else '',adjudication_retrieved_at=ad.get('retrieved_at','') if ad else '')
        rows.append(r)
    reviews=pd.DataFrame(rows)
    assert set(reviews.sample_id)==set(sample.sample_id)
    d=sample.merge(reviews,on=['sample_id','fid','event_ID'],validate='one_to_one',suffixes=('','_review'))
    outcomes=d.review_outcome;labels=sorted(set(joined.review_outcome_a)|set(joined.review_outcome_b))
    agree=float((joined.review_outcome_a==joined.review_outcome_b).mean())
    expected=sum(float(joined.review_outcome_a.eq(x).mean()*joined.review_outcome_b.eq(x).mean()) for x in labels)
    kappa=(agree-expected)/(1-expected) if expected<1 else np.nan
    metrics=pd.DataFrame([dict(metric='percentage_agreement',value=100*agree),dict(metric='cohens_kappa',value=kappa)])
    save(metrics,OUT/'inter-rater-agreement.csv');save(reviews,OUT/'stress-test-reviews.csv')
    return d,metrics

def rates(d):
    frame=read(OUT/'inputs/random-sample-frame.csv');alloc=read(OUT/'sample-stratum-allocation.csv')
    rows=[]
    definitions={'operational_noncorrect_including_unresolved':~d.review_outcome.isin(GOOD),
                 'verified_wrong_lower_bound':d.review_outcome.isin(WRONG)&d.evidence_status_review.eq('verified') if 'evidence_status_review' in d else d.review_outcome.isin(WRONG)&d.evidence_status.eq('verified'),
                 'unresolved_fraction':d.review_outcome.eq('unresolved')}
    for metric,y in definitions.items():
        d=d.copy();d['_y']=y.astype(float)
        for variable in ['overall','World.Region','hazard','precision_level']:
            groups=[('all',d)] if variable=='overall' else list(d.groupby(variable))
            for label,g in groups:
                base=g[g.sample_arm=='stratified'];strata=set(base.stratum)
                pop=frame[frame.stratum.isin(strata)];N=len(pop)
                total=variance=0.0
                for st,z in base.groupby('stratum'):
                    nh=len(z);Nh=int(frame.stratum.eq(st).sum());mu=z._y.mean()
                    total+=Nh*mu
                    variance+=Nh**2*(1-nh/Nh)*float(z._y.var(ddof=1) if nh>1 else 0)/nh
                estimate=total/N if N else np.nan;se=math.sqrt(max(0,variance))/N if N else np.nan
                ci_low=max(0,estimate-1.96*se);ci_high=min(1,estimate+1.96*se)
                ci_method='approximate normal stratified SRS finite-population design variance'
                if se==0 and N>len(base):
                    weights=pd.to_numeric(base.design_weight);neff=float(weights.sum()**2/(weights**2).sum());z=1.96
                    centre=(estimate+z*z/(2*neff))/(1+z*z/neff)
                    half=z*math.sqrt(estimate*(1-estimate)/neff+z*z/(4*neff*neff))/(1+z*z/neff)
                    ci_low=max(0,centre-half);ci_high=min(1,centre+half)
                    ci_method='approximate weighted-Wilson fallback (Kish effective n) because observed stratified variance is zero'
                rows.append(dict(arm='stratified',domain=variable,category=label,metric=metric,n=len(base),population=N,estimate=estimate,ci_low=ci_low,ci_high=ci_high,ci_method=ci_method,evidence_status='inferred',interpretation='Operational noncorrect includes unresolved; verified-wrong estimate is a lower bound, not a complete error rate.'))
        pps=d[d.sample_arm=='pps_additional'];prob=pd.to_numeric(pps.pps_conditional_inclusion_probability);Nr=len(frame)-600
        estimate=float((pps._y/prob).sum()/Nr);variance=float(((1-prob)*(pps._y/prob)**2).sum()/Nr**2);se=math.sqrt(variance)
        rows.append(dict(arm='pps_additional_conditional_residual_frame',domain='overall',category='all',metric=metric,n=len(pps),population=Nr,estimate=estimate,ci_low=max(0,estimate-1.96*se) if se else 0,ci_high=min(1,estimate+1.96*se) if se else 1,ci_method='approximate conservative Poisson-style variance; pivotal joint inclusion probabilities unavailable',evidence_status='inferred',interpretation='Conditional on realised base exclusion; not unconditional combined sample. Zero observed variance yields uninformative interval.'))
    result=pd.DataFrame(rows);result['coordinate_basis']='Random-sample model frame incorporating prior geocoding corrections.';save(result,OUT/'error-rates.csv')

if __name__ == "__main__":
    reviews, _ = merge_reviews()
    rates(reviews)
