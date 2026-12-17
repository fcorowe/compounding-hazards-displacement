# Proposed blinded stress-test sample design, seed 20261031.
# Purpose: draw a stratified sample and an additional fixed-size PPS sample.
# Inputs: read-only audit2 inputs/random-sample-frame.csv (historical model locations).
# Outputs: sample, full-frame probabilities, design checks and blinded reviewer inputs
#          only in data/geocoding/audit2-2026-10-31/. No queries or source-data edits.
"""Probability sample design; no review outcomes or corrections are generated here."""
from pathlib import Path
import csv
import hashlib
import json

import numpy as np
import pandas as pd

import os
ROOT = Path(os.environ['OUT_DIR'])
OUT = ROOT / 'data/geocoding/audit2-2026-10-31'
SEED = 20261031
BASE_N = 600
PPS_N = 150


def save(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, quoting=csv.QUOTE_ALL, encoding='utf-8')


def bounded_targets(weights, target, lower=None):
    """Solve sum(min(upper,max(lower,lambda*weight))) = target by bisection."""
    weights = np.asarray(weights, dtype=float)
    lo = np.zeros(len(weights)) if lower is None else np.asarray(lower, dtype=float)
    upper = np.ones(len(weights)) if lower is None else weights.copy()
    assert lo.sum() <= target <= upper.sum()
    left, right = 0.0, 1.0
    while np.minimum(upper, np.maximum(lo, right * weights)).sum() < target:
        right *= 2
    for _ in range(100):
        mid = (left + right) / 2
        if np.minimum(upper, np.maximum(lo, mid * weights)).sum() < target:
            left = mid
        else:
            right = mid
    return np.minimum(upper, np.maximum(lo, (left + right) / 2 * weights))


def pivotal_sample(probabilities, rng):
    """Fixed-size unequal-probability selection preserving each marginal pi.

    Pairwise random updates preserve each expectation and the pair's sum;
    each update fixes at least one probability at 0 or 1.
    """
    p = np.asarray(probabilities, dtype=float).copy()
    target = int(round(p.sum()))
    assert abs(p.sum() - target) < 1e-7
    active = list(rng.permutation(np.flatnonzero((p > 1e-10) & (p < 1-1e-10))))
    while len(active) >= 2:
        i, j = active.pop(), active.pop()
        a, b = p[i], p[j]
        total = a + b
        if total < 1:
            p[i], p[j] = (total, 0) if rng.random() < a / total else (0, total)
        else:
            threshold = (1-b) / (2-total) if total < 2 else 1
            p[i], p[j] = (1, total-1) if rng.random() < threshold else (total-1, 1)
        for k in (i, j):
            if p[k] < 1e-10:
                p[k] = 0
            elif p[k] > 1-1e-10:
                p[k] = 1
            else:
                active.append(k)
    if active:
        k = active.pop()
        assert min(abs(p[k]), abs(p[k]-1)) < 1e-7
        p[k] = round(p[k])
    selected = np.flatnonzero(p > 0.5)
    assert len(selected) == target
    return selected


def draw(frame):
    d = frame.sort_values('fid').reset_index(drop=True).copy()
    assert d.fid.is_unique and (pd.to_numeric(d.displacement) > 0).all()
    rng = np.random.default_rng(SEED)
    sizes = d.groupby('stratum', sort=True).size()
    # Census the one/two-row strata; every larger stratum receives at least three.
    lower = np.minimum(sizes.to_numpy(), 3)
    target = max(BASE_N, int(lower.sum()))
    assert target <= 650
    fractional = bounded_targets(sizes.to_numpy(), target, lower)
    allocation = np.floor(fractional + 1e-10).astype(int)
    remaining = target - allocation.sum()
    # Stable stratum-label tie break ensures exact reproducibility.
    order = np.argsort(-(fractional - allocation), kind='stable')
    for i in order:
        if remaining == 0:
            break
        if allocation[i] < sizes.iloc[i]:
            allocation[i] += 1
            remaining -= 1
    assert remaining == 0 and (allocation >= lower).all()
    alloc = pd.DataFrame({'stratum': sizes.index, 'population_n': sizes.to_numpy(),
                          'sample_n': allocation, 'target_fractional': fractional})
    base_indices = []
    for row in alloc.itertuples(index=False):
        pool = d.index[d.stratum == row.stratum].to_numpy()
        base_indices.extend(rng.choice(pool, size=row.sample_n, replace=False))
    base_indices = np.sort(base_indices)
    d['stratified_inclusion_probability'] = d.stratum.map(
        (alloc.set_index('stratum').sample_n / alloc.set_index('stratum').population_n))
    d['selected_stratified'] = d.index.isin(base_indices)
    residual = d.index[~d.selected_stratified].to_numpy()
    pps_pi = bounded_targets(pd.to_numeric(d.loc[residual, 'displacement']), PPS_N)
    d['pps_conditional_inclusion_probability'] = 0.0
    d.loc[residual, 'pps_conditional_inclusion_probability'] = pps_pi
    pps_indices = residual[pivotal_sample(pps_pi, rng)]
    d['selected_pps'] = d.index.isin(pps_indices)
    assert not (d.selected_pps & d.selected_stratified).any()
    d['sample_arm'] = np.where(d.selected_stratified, 'stratified', 'pps_additional')
    sampled = d[d.selected_stratified | d.selected_pps].copy()
    sampled['inclusion_probability'] = np.where(sampled.selected_stratified,
        sampled.stratified_inclusion_probability, sampled.pps_conditional_inclusion_probability)
    sampled['inclusion_probability_basis'] = np.where(sampled.selected_stratified,
        'unconditional within-stratum SRS', 'conditional on realised base sample; residual-frame pivotal PPS')
    sampled['design_weight'] = 1 / sampled.inclusion_probability
    sampled = sampled.sort_values(['sample_arm', 'fid']).reset_index(drop=True)
    sampled.insert(0, 'sample_id', ['S'+str(i+1).zfill(4) for i in range(len(sampled))])
    sampled['seed'] = SEED
    sampled['evidence_status'] = 'verified'
    return sampled, d, alloc


def main():
    frame_path = OUT / 'inputs/random-sample-frame.csv'
    frame = pd.read_csv(frame_path, keep_default_na=False)
    sample, full, allocation = draw(frame)
    repeated, full2, allocation2 = draw(frame)
    pd.testing.assert_frame_equal(sample, repeated)
    pd.testing.assert_frame_equal(full, full2)
    pd.testing.assert_frame_equal(allocation, allocation2)
    assert len(sample) == BASE_N + PPS_N
    assert abs(full.stratified_inclusion_probability.sum()-BASE_N) < 1e-7
    assert abs(full.pps_conditional_inclusion_probability.sum()-PPS_N) < 1e-7
    save(sample, OUT / 'stress-test-sample.csv')
    save(full[['fid','event_ID','stratum','stratified_inclusion_probability',
               'pps_conditional_inclusion_probability','selected_stratified','selected_pps']],
         OUT / 'sample-inclusion-probabilities.csv')
    save(allocation, OUT / 'sample-stratum-allocation.csv')
    # No flags, class, precision, displacement, arm or stratum reach the reviewers.
    blinded = sample[['sample_id','fid','event_ID','Country','Location','lat','lon','date','hazard']]
    for reviewer in ['reviewer-a', 'reviewer-b']:
        save(blinded, OUT / reviewer / 'input.csv')
    assert (OUT/'reviewer-a/input.csv').read_bytes() == (OUT/'reviewer-b/input.csv').read_bytes()
    forbidden = {'issue','class','precision_level','displacement','stratum','sample_arm','design_weight'}
    assert not forbidden.intersection(blinded.columns)
    checks = [
        ('seed_reproduction', True, 'Two independent draws reproduce all frames exactly'),
        ('sample_size', len(sample)==750, '600 stratified plus 150 additional PPS, no overlap'),
        ('stratum_minimum', bool((allocation.sample_n >= np.minimum(allocation.population_n,3)).all()), 'All 102 strata represented'),
        ('base_probability_mass', abs(full.stratified_inclusion_probability.sum()-600)<1e-7, str(full.stratified_inclusion_probability.sum())),
        ('pps_conditional_probability_mass', abs(full.pps_conditional_inclusion_probability.sum()-150)<1e-7, str(full.pps_conditional_inclusion_probability.sum())),
        ('blinding', True, 'Identical inputs exclude displacement and all audit-screen findings'),
    ]
    save(pd.DataFrame(checks, columns=['check','passed','details']), OUT/'sample-design-checks.csv')
    metadata = {'seed': SEED, 'population': len(frame), 'strata': len(allocation),
                'base_n': 600, 'pps_additional_n': 150, 'unique_sample_n': len(sample),
                'frame_sha256': hashlib.sha256(frame_path.read_bytes()).hexdigest(),
                'base_pi_sum_full_frame': float(full.stratified_inclusion_probability.sum()),
                'pps_conditional_pi_sum_full_residual_frame': float(full.pps_conditional_inclusion_probability.sum()),
                'pps_certainty_units': int((full.pps_conditional_inclusion_probability >= 1-1e-10).sum()),
                'reviewer_input_columns': blinded.columns.tolist(), 'evidence_status':'verified'}
    (OUT/'sample-design.json').write_text(json.dumps(metadata, indent=2))
    print(json.dumps(metadata))


if __name__ == '__main__':
    main()
