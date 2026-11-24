"""Threshold-sensitivity v4 analysis (protocol THRESHOLD_SENSITIVITY_V4_2026-11-07.md).

Re-implements the FTV_PE observation operator on the fixed development sample,
validates it against the source retained mask, then perturbs only the PE threshold.
No refitting; frozen v3 interval rows are read for repetition 0 only.
"""
from pathlib import Path
import hashlib, json, sys
import numpy as np
import pandas as pd
import pydicom
from scipy import ndimage as ndi

B = Path(__file__).resolve().parent
R = B.parents[1]
O = B / 'threshold_sensitivity_v4'
THRESHOLDS = [50, 60, 70, 80, 90, 100]
BAND = [60, 70, 80]
VARIANTS = {'inplane8': np.array([[[0, 0, 0], [0, 0, 0], [0, 0, 0]], [[1, 1, 1], [1, 0, 1], [1, 1, 1]], [[0, 0, 0], [0, 0, 0], [0, 0, 0]]]),
            'full26': np.ones((3, 3, 3), int) - np.pad([[[1]]], 1)}
MIN_NEIGHBOURS = 4


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load_visit(rec):
    m = pydicom.dcmread(R / rec['mask']['file'])
    raw = m.pixel_array.astype(np.uint8)
    if raw.ndim == 2: raw = raw[None]
    shared = m.SharedFunctionalGroupsSequence[0]
    iop = np.array(shared.PlaneOrientationSequence[0].ImageOrientationPatient, float)
    spacing = np.array(shared.PixelMeasuresSequence[0].PixelSpacing, float)
    normal = np.cross(iop[:3], iop[3:])
    pos = np.array([g.PlanePositionSequence[0].ImagePositionPatient for g in m.PerFrameFunctionalGroupsSequence], float)
    gaps = np.diff(np.sort(pos @ normal))
    assert (gaps > 0).all() and np.allclose(gaps, np.median(gaps), rtol=1e-3, atol=1e-3)
    voxel_ml = float(np.prod(spacing) * np.median(gaps) / 1000)
    phases = rec['source_phases']
    # Deviation D1 (2026-11-08): 4 masks declare Rows/Columns swapped relative to the DCE series
    # with identical orientation and spacing; the pixel buffer is in DCE layout, so it is re-read
    # with the DCE (Rows, Columns). Decided from header geometry, applied to every such visit.
    d0 = pydicom.dcmread(R / rec['dce_objects'][0]['file'], stop_before_pixels=True)
    if (d0.Rows, d0.Columns) != raw.shape[1:] and (d0.Columns, d0.Rows) == raw.shape[1:]:
        raw = raw.reshape(raw.shape[0], d0.Rows, d0.Columns)
    vol = np.full((3,) + raw.shape, np.nan)
    for obj in rec['dce_objects']:
        k = phases.index(obj['TemporalPositionIdentifier'])
        d = pydicom.dcmread(R / obj['file'])
        p = np.array(d.ImagePositionPatient, float)
        dist = np.linalg.norm(pos - p, axis=1); f = int(np.argmin(dist))
        if dist[f] > 1e-2: continue  # DCE slice outside cropped mask frames
        assert (d.Rows, d.Columns) == raw.shape[1:] and np.allclose(d.ImageOrientationPatient, iop, atol=1e-4)
        vol[k, f] = d.pixel_array.astype(float) * float(getattr(d, 'RescaleSlope', 1)) + float(getattr(d, 'RescaleIntercept', 0))
    missing = int(np.isnan(vol).any(axis=(2, 3)).sum())
    assert missing == 0, f'{missing} phase-frames unmatched'
    return raw, vol, voxel_ml, normal, pos


def operator(raw, vol, t, kernel):
    s0, se = vol[0], vol[1]
    with np.errstate(divide='ignore', invalid='ignore'):
        pe = np.where(s0 > 0, 100 * (se - s0) / s0, -np.inf)
    base = ((raw & 32) == 0) & ((raw & 64) == 0) & ((raw & 16) == 0)
    cand = base & (pe >= t)
    if kernel is None: return cand
    nb = ndi.convolve(cand.astype(np.int16), kernel, mode='constant', cval=0)
    return cand & (nb >= MIN_NEIGHBOURS)


def dice(a, b):
    s = a.sum() + b.sum()
    return 1.0 if s == 0 else 2 * (a & b).sum() / s


def per_visit(manifest, sample):
    rows = []
    for key, rec in manifest.items():
        if rec.get('status') != 'complete': continue
        sm = sample[key]
        raw, vol, vml, _, _ = load_visit(rec)
        src = raw == 0
        ts = sm['pe_threshold_percent']
        out = dict(key=key, canonical_patient_key=rec['canonical_patient_key'], visit=rec['visit'], stratum=sm['stratum'],
                   weight=sm['weight'], source_threshold=ts, voxel_ml=vml, source_ftv_pe_ml=sm['source_ftv_pe_ml'],
                   source_mask_ml=src.sum() * vml, frames=raw.shape[0])
        for name, k in [('nofilter', None)] + list(VARIANTS.items()):
            rec_src = operator(raw, vol, ts, k)
            out[f'dice_{name}'] = dice(rec_src, src)
            out[f'rec_src_ml_{name}'] = rec_src.sum() * vml
            for t in THRESHOLDS:
                out[f'V{t}_{name}'] = operator(raw, vol, t, k).sum() * vml
        rows.append(out)
        print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items() if k.startswith(('key', 'dice', 'source_'))}), flush=True)
    return pd.DataFrame(rows)


def wmean(x, w):
    x, w = np.asarray(x, float), np.asarray(w, float)
    return float(np.sum(x * w) / np.sum(w))


def boot(df, fn, n=2000, seed=20261107):
    rng = np.random.default_rng(seed); vals = []
    groups = [g for _, g in df.groupby('stratum')]
    for _ in range(n):
        res = pd.concat([g.iloc[rng.integers(0, len(g), len(g))] for g in groups])
        vals.append(fn(res))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def main():
    sample_freeze = json.loads((O / 'sample_freeze.json').read_text(encoding='utf-8'))
    proto = (B / 'THRESHOLD_SENSITIVITY_V4_2026-11-07.md').read_bytes()
    cut = proto.find(b'\n## Deviation log')  # appended deviations are outside the frozen text
    assert sample_freeze['protocol_sha256'] == hashlib.sha256(proto if cut < 0 else proto[:cut]).hexdigest()
    sample = {s['canonical_patient_key'] + '|' + s['visit']: s for s in sample_freeze['sample']}
    part = pd.read_csv(B / 'baseline_results/partition_manifest.csv')
    reserved = set(part.loc[part.role.ne('development'), 'canonical_patient_key'])
    assert not reserved & {s['canonical_patient_key'] for s in sample.values()}
    manifest = json.loads((O / 'retrieval_manifest.json').read_text(encoding='utf-8'))
    pv = per_visit(manifest, sample)
    pv.to_csv(O / 'per_visit_operator.csv', index=False)
    if '--reproduction-only' in sys.argv:
        print(pv[[c for c in pv if c.startswith('dice')]].describe().to_string()); return
    # variant chosen only by reproduction of the source mask
    med = {v: float(pv[f'dice_{v}'].median()) for v in ['nofilter'] + list(VARIANTS)}
    chosen = max(VARIANTS, key=lambda v: med[v])
    gate = med[chosen] >= 0.95
    summary = dict(visits=len(pv), patients=pv.canonical_patient_key.nunique(), median_dice=med, chosen_variant=chosen,
                   gate_pass=gate, reserved_read=False, pcr_read=False)
    for t in THRESHOLDS:
        pv[f'V{t}'] = pv[f'V{t}_{chosen}']
    pv['Vrec_src'] = pv[f'rec_src_ml_{chosen}']
    for t in THRESHOLDS:
        pv[f'y{t}'] = np.log1p(pv.source_ftv_pe_ml) + np.log1p(pv[f'V{t}']) - np.log1p(pv['Vrec_src'])
        pv[f'zero{t}'] = pv[f'V{t}'] == 0
    pv['src_zero'] = pv.source_ftv_pe_ml == 0
    pv['dV_ml_60'] = pv.V60 - pv.Vrec_src; pv['dV_ml_80'] = pv.V80 - pv.Vrec_src
    pv['dy_60'] = pv.y60 - np.log1p(pv.source_ftv_pe_ml); pv['dy_80'] = pv.y80 - np.log1p(pv.source_ftv_pe_ml)
    pv['band_width'] = pv[[f'y{t}' for t in BAND]].max(axis=1) - pv[[f'y{t}' for t in BAND]].min(axis=1)
    pv['flip_60'] = pv.zero60 != pv.src_zero; pv['flip_80'] = pv.zero80 != pv.src_zero
    pv.to_csv(O / 'per_visit_operator.csv', index=False)

    # 2. operator sensitivity
    sens = []
    for (visit, stratum), g in list(pv.groupby(['visit', 'stratum'])) + [((v, 'weighted_all'), pv[pv.visit == v]) for v in ['T1', 'T3']]:
        w = g.weight if stratum == 'weighted_all' else np.ones(len(g))
        sens.append(dict(visit=visit, stratum=stratum, n=len(g),
                         median_src_ml=float(g.source_ftv_pe_ml.median()),
                         mean_abs_dy_60=wmean(g.dy_60.abs(), w), mean_abs_dy_80=wmean(g.dy_80.abs(), w),
                         median_rel_change_60=float(((g.V60 - g.Vrec_src) / g.Vrec_src.replace(0, np.nan)).median()),
                         median_rel_change_80=float(((g.V80 - g.Vrec_src) / g.Vrec_src.replace(0, np.nan)).median()),
                         mean_band_width=wmean(g.band_width, w),
                         zero_flip_rate_60=wmean(g.flip_60, w), zero_flip_rate_80=wmean(g.flip_80, w)))
    sens = pd.DataFrame(sens); sens.to_csv(O / 'operator_sensitivity.csv', index=False)

    # 3-4. frozen intervals versus perturbed T3 targets
    ev = pd.read_csv(B / 'measurement_robustness_v3/development_evaluation_rows90.csv')
    ev = ev[ev.repetition.eq(0)]
    t3 = pv[pv.visit.eq('T3')].set_index('canonical_patient_key')
    ev = ev[ev.canonical_patient_key.isin(t3.index)].join(t3, on='canonical_patient_key', rsuffix='_op')
    assert np.allclose(ev.observed_y3, np.log1p(ev.source_ftv_pe_ml), atol=1e-6)
    ridge = ev[ev.method.eq('ridge_scaled_calibrated')].set_index('canonical_patient_key')
    cov = []
    for method, g in ev.groupby('method'):
        for t in THRESHOLDS:
            c = (g[f'y{t}'] >= g.lower) & (g[f'y{t}'] <= g.upper)
            row = dict(method=method, threshold=t, n=len(g), weighted_coverage=wmean(c, g.weight))
            for s in ['zero', 'le1', 'gt1']:
                row[f'coverage_{s}'] = float(c[g.stratum.eq(s)].mean())
            cov.append(row)
        lo, hi = g[[f'y{t}' for t in BAND]].min(axis=1), g[[f'y{t}' for t in BAND]].max(axis=1)
        ov = (g.upper >= lo) & (g.lower <= hi)
        cov.append(dict(method=method, threshold='band60-80_overlap', n=len(g), weighted_coverage=wmean(ov, g.weight),
                        **{f'coverage_{s}': float(ov[g.stratum.eq(s)].mean()) for s in ['zero', 'le1', 'gt1']}))
    cov = pd.DataFrame(cov); cov.to_csv(O / 'interval_coverage_by_threshold.csv', index=False)
    err = (ridge.point_prediction - ridge.observed_y3).abs()
    within = err <= ridge.band_width / 2
    summary['ridge_error_within_band_halfwidth_weighted'] = wmean(within, ridge.weight)
    summary['ridge_error_within_band_by_stratum'] = {s: float(within[ridge.stratum.eq(s)].mean()) for s in ['zero', 'le1', 'gt1']}
    summary['ridge_weighted_MAE'] = wmean(err, ridge.weight)
    summary['T3_weighted_mean_band_width'] = wmean(t3.band_width, t3.weight)

    # bootstrap for key weighted summaries
    t3d = t3.reset_index()
    summary['bootstrap'] = {
        'T3_mean_band_width': boot(t3d, lambda d: wmean(d.band_width, d.weight)),
        'T3_zero_flip_80': boot(t3d, lambda d: wmean(d.flip_80, d.weight)),
        'T3_zero_flip_60': boot(t3d, lambda d: wmean(d.flip_60, d.weight)),
    }
    for m in ['bayesian_raw', 'linear_quantile_cqr']:
        g = ev[ev.method.eq(m)].reset_index(drop=True)
        for t in [60, 80]:
            summary['bootstrap'][f'{m}_coverage_t{t}'] = boot(g, lambda d, t=t: wmean((d[f'y{t}'] >= d.lower) & (d[f'y{t}'] <= d.upper), d.weight))
    (O / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(json.dumps(summary, indent=1))
    print(sens.round(3).to_string())
    print(cov[cov.method.isin(['bayesian_raw', 'linear_quantile_cqr'])].round(3).to_string())


if __name__ == '__main__':
    main()
