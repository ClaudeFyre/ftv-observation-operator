"""Reserved-center confirmation v1, tertiary measurement-aware analysis (descriptive, no tests).

Applies the development-validated FTV_PE operator (3D 26-neighbour, at least 4 neighbours,
loader rule D1) to reserved T3 visits at PE 60 and 80, and reports coverage of the frozen
CQR and Bayesian intervals from confirmation_rows.csv against the perturbed targets.

--dry-run   development: v4 T3 visits + frozen repetition-0 rows; must reproduce v4 per-visit volumes.
--execute   reserved: requires freeze.json (hashes match), confirmation_rows.csv and the tertiary
            retrieval manifest; refuses if its output already exists.
"""
from pathlib import Path
import hashlib, json, sys
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_threshold_sensitivity_v4 as V4

B = Path(__file__).resolve().parent
O = B / 'confirmation_v1'
T = O / 'tertiary'
KERNEL = V4.VARIANTS['full26']
METHODS = ['linear_quantile_cqr', 'bayesian_raw']
THR = [60, 80]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def volumes(manifest, source):
    """source: key -> (canonical_patient_key, source_ftv_pe_ml, source_threshold)."""
    out = []
    for key, rec in manifest.items():
        pk, ftv, ts = source[key]
        row = dict(key=key, canonical_patient_key=pk, source_ftv_pe_ml=ftv, source_threshold=ts, status=rec.get('status'))
        if rec.get('status') == 'complete':
            try:
                raw, vol, vml, _, _ = V4.load_visit(rec)
                src = raw == 0
                rec_src = V4.operator(raw, vol, ts, KERNEL)
                row.update(dice_source=V4.dice(rec_src, src), source_mask_ml=src.sum() * vml, Vrec_src=rec_src.sum() * vml,
                           **{f'V{t}': V4.operator(raw, vol, t, KERNEL).sum() * vml for t in THR})
            except Exception as e:  # reported per visit, never imputed
                row.update(status='load_failed', error=f'{type(e).__name__}: {e}')
        out.append(row)
    v = pd.DataFrame(out)
    ok = v.status.eq('complete')
    for t in THR:
        v.loc[ok, f'y{t}'] = np.log1p(v.source_ftv_pe_ml) + np.log1p(v[f'V{t}']) - np.log1p(v.Vrec_src)
    v.loc[ok, 'band_width'] = (v.loc[ok, [f'y{t}' for t in THR] + ['source_ftv_pe_ml']]
                               .assign(y70=lambda d: np.log1p(d.source_ftv_pe_ml)).drop(columns='source_ftv_pe_ml')
                               .agg(lambda r: r.max() - r.min(), axis=1))
    return v


def coverage(v, rows):
    ok = v[v.status.eq('complete')].set_index('canonical_patient_key')
    res = dict(visits=len(v), analysed=len(ok), not_analysed=v.loc[~v.status.eq('complete'), ['key', 'status']].to_dict('records'),
               median_dice_source=float(ok.dice_source.median()), dice_below_095=int((ok.dice_source < 0.95).sum()),
               mean_band_width=float(ok.band_width.mean()), zero_flip_60=int(((ok.V60 > 0) != (ok.source_ftv_pe_ml > 0)).sum()),
               zero_flip_80=int(((ok.V80 > 0) != (ok.source_ftv_pe_ml > 0)).sum()), methods={})
    for m in METHODS:
        g = rows[rows.method.eq(m)].join(ok[[f'y{t}' for t in THR]], on='canonical_patient_key', how='inner')
        assert np.allclose(g.observed_y3, np.log1p(ok.loc[g.canonical_patient_key, 'source_ftv_pe_ml']), atol=1e-6)
        r = dict(n=len(g), coverage_source=float(((g.observed_y3 >= g.lower) & (g.observed_y3 <= g.upper)).mean()))
        for t in THR:
            r[f'coverage_t{t}'] = float(((g[f'y{t}'] >= g.lower) & (g[f'y{t}'] <= g.upper)).mean())
        lo = g[[f'y{t}' for t in THR] + ['observed_y3']].min(axis=1); hi = g[[f'y{t}' for t in THR] + ['observed_y3']].max(axis=1)
        r['band60_80_overlap'] = float(((g.upper >= lo) & (g.lower <= hi)).mean())
        r['per_center'] = {s: {f'coverage_t{t}': float(((h[f'y{t}'] >= h.lower) & (h[f'y{t}'] <= h.upper)).mean()) for t in THR} | dict(n=len(h))
                           for s, h in g.groupby('site_id')}
        res['methods'][m] = r
    return res


def dry_run():
    T.mkdir(parents=True, exist_ok=True)
    O4 = V4.O
    sf = json.loads((O4 / 'sample_freeze.json').read_text(encoding='utf-8'))
    source = {s['canonical_patient_key'] + '|' + s['visit']: (s['canonical_patient_key'], s['source_ftv_pe_ml'], s['pe_threshold_percent'])
              for s in sf['sample'] if s['visit'] == 'T3'}
    man = {k: r for k, r in json.loads((O4 / 'retrieval_manifest.json').read_text(encoding='utf-8')).items() if k in source}
    v = volumes(man, source)
    ref = pd.read_csv(O4 / 'per_visit_operator.csv').set_index('key').loc[v.key]
    diff = max(float(np.max(np.abs(v[f'V{t}'].to_numpy() - ref[f'V{t}_full26'].to_numpy()))) for t in THR)
    ev = pd.read_csv(B / 'measurement_robustness_v3/development_evaluation_rows90.csv').query('repetition == 0')
    ev = ev[ev.canonical_patient_key.isin(v.canonical_patient_key)]
    res = coverage(v, ev)
    # unweighted v4 reference coverage for the same rows
    pv = pd.read_csv(O4 / 'per_visit_operator.csv'); t3 = pv[pv.visit.eq('T3')].set_index('canonical_patient_key')
    chk = {}
    for m in METHODS:
        g = ev[ev.method.eq(m)].join(t3[['y60', 'y80']], on='canonical_patient_key')
        chk[m] = {f't{t}': float(((g[f'y{t}'] >= g.lower) & (g[f'y{t}'] <= g.upper)).mean()) for t in THR}
    match = all(abs(res['methods'][m][f'coverage_t{t}'] - chk[m][f't{t}']) < 1e-12 for m in METHODS for t in THR)
    out = dict(mode='dry_run_development_v4_T3', max_abs_volume_diff_vs_v4=diff, coverage_matches_v4=match,
               reproduction_pass=bool(diff < 1e-9 and match), result=res, reserved_read=False)
    (T / 'dry_run.json').write_text(json.dumps(out, indent=2, default=float), encoding='utf-8')
    print(json.dumps({k: v_ for k, v_ in out.items() if k != 'result'}, default=float))
    print(json.dumps(res['methods'], indent=1, default=float))


def execute():
    freeze = json.loads((O / 'freeze.json').read_text(encoding='utf-8'))
    assert all(sha(B / p) == h for p, h in freeze['hashes'].items()), 'frozen inputs changed'
    out = T / 'tertiary_result.json'
    assert not out.exists(), 'tertiary already executed'
    rows = pd.read_csv(O / 'confirmation_rows.csv')
    sel = json.loads((T / 'reserved_t3_visits.json').read_text(encoding='utf-8'))
    source = {s['canonical_patient_key'] + '|T3': (s['canonical_patient_key'], s['source_ftv_pe_ml'], s['pe_threshold_percent']) for s in sel['visits']}
    man = json.loads((T / 'retrieval_manifest.json').read_text(encoding='utf-8'))
    for k in source:  # visits never retrieved are reported, not dropped silently
        man.setdefault(k, dict(status='not_retrieved'))
    v = volumes({k: man[k] for k in source}, source)
    v.to_csv(T / 'tertiary_per_visit.csv', index=False)
    res = coverage(v, rows)
    out.write_text(json.dumps(dict(mode='confirmation_tertiary', result=res), indent=2, default=float), encoding='utf-8')
    print(json.dumps(res, indent=1, default=float))


if __name__ == '__main__':
    if '--dry-run' in sys.argv: dry_run()
    elif '--execute' in sys.argv: execute()
    else: print(__doc__)
