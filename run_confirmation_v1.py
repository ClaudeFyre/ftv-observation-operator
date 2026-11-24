"""Reserved-center confirmation v1 (CONFIRMATION_PROTOCOL_V1 draft).

--dry-run   development only: refit on outer folds 1-4, predict fold 0 (repetition-0
            calibration), and require reproduction of the frozen v1/v2/baseline outputs;
            then exercise the statistics code on that pseudo test set.
--execute   reserved 148 patients, exactly once; requires confirmation_v1/freeze.json
            whose hashes match, and refuses if any output already exists.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '2'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
from pathlib import Path
import hashlib, json, sys
import numpy as np
import pandas as pd
from scipy.stats import norm, t as student, binomtest
from sklearn.model_selection import GroupKFold, GridSearchCV
from uq_methods_v1 import (ridge_pipeline, fit_ridge, calibration_options, calibration_quantile, preprocessor,
                           fit_centered_bayes, centered_bayes_predict, ols_state, ols_predict, stable_hashes)
from run_quantile_comparators_v2 import fit_quantiles
from run_baselines import pipeline as baseline_pipeline

B = Path(__file__).resolve().parent
O = B / 'confirmation_v1'
CFG = json.loads((B / 'uncertainty_config_v1.json').read_text(encoding='utf-8'))
BCFG = json.loads((B / 'pilot_config.json').read_text(encoding='utf-8'))
LEVEL = 0.9
SEED = 20261107
RETENTIONS = np.round(np.arange(.5, 1.001, .05), 2)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def prepare(df):
    df = df.copy().sort_values('canonical_patient_key').reset_index(drop=True)
    df['y0'] = np.log1p(df.ftv_pe_ml_T0); df['y1'] = np.log1p(df.ftv_pe_ml_T1)
    df['age'] = pd.to_numeric(df.age_at_screening, errors='coerce')
    df['early_days'] = df.elapsed_days_from_T0_shifted_dates_T1
    df['y3'] = np.log1p(df.ftv_pe_ml_T3)
    return df


def fit_predict(fit, test, cal_sites):
    g = fit.site_id_T0.to_numpy()
    cal = fit.site_id_T0.isin(cal_sites).to_numpy()
    tr, ca = fit[~cal], fit[cal]
    ytr, yca = tr.y3.to_numpy(), ca.y3.to_numpy()
    gtr = g[~cal]
    assert not set(gtr) & set(cal_sites) and not set(test.site_id_T0) & set(g)
    ridge, alpha = fit_ridge(tr, ytr, gtr, CFG)
    rcal = np.maximum(0, ridge.predict(ca)); rval = np.maximum(0, ridge.predict(test))
    residual = np.full(len(tr), np.nan)
    for a, b in GroupKFold(CFG['inner_folds']).split(tr, ytr, gtr):
        local, _ = fit_ridge(tr.iloc[a], ytr[a], gtr[a], CFG)
        residual[b] = np.abs(ytr[b] - np.maximum(0, local.predict(tr.iloc[b])))
    scale = ridge_pipeline(CFG['scale_alpha']).fit(tr, np.log(residual + CFG['scale_residual_epsilon']))
    scal = np.exp(np.clip(scale.predict(ca), *CFG['scale_log_bounds'])); sval = np.exp(np.clip(scale.predict(test), *CFG['scale_log_bounds']))
    prep = preprocessor(); ztr = prep.fit_transform(tr); zcal = prep.transform(ca); zval = prep.transform(test)
    bayes = fit_centered_bayes(ztr, ytr); bmcal, bscal, _ = centered_bayes_predict(bayes, zcal); bmval, bsval, _ = centered_bayes_predict(bayes, zval)
    bcal, bval = np.maximum(0, bmcal), np.maximum(0, bmval)
    unknown = ~test.arm.isin(tr.arm.unique()).to_numpy()
    ols = ols_state(ztr, ytr); om, osd, _, _ = ols_predict(ols, zval, unknown, CFG['row_span_relative_tolerance'])
    qc = calibration_quantile(np.abs(yca - rcal), LEVEL); qa = calibration_quantile(np.abs(yca - rcal) / scal, LEVEL)
    qb = calibration_quantile(np.abs(yca - bcal) / bscal, LEVEL)
    z = norm.ppf((1 + LEVEL) / 2); tc = student.ppf((1 + LEVEL) / 2, ols['dof'])
    methods = {'ridge_constant_calibrated': (rval, rval - qc, rval + qc),
               'ridge_scaled_calibrated': (rval, rval - qa * sval, rval + qa * sval),
               'bayesian_raw': (bval, bmval - z * bsval, bmval + z * bsval),
               'bayesian_scaled_calibrated': (bval, bval - qb * bsval, bval + qb * bsval),
               'ols_student_predictive': (np.maximum(0, om), om - tc * osd, om + tc * osd)}
    out = {m: (p, np.maximum(0, lo), np.maximum(0, hi)) for m, (p, lo, hi) in methods.items()}
    for fam in ['linear_quantile', 'hist_quantile']:
        craw, vraw, _ = fit_quantiles(fam, tr, ytr, gtr, ca, test)
        cs, vs = np.maximum(0, np.sort(craw, axis=1)), np.maximum(0, np.sort(vraw, axis=1))
        corr = calibration_quantile(np.maximum.reduce([cs[:, 0] - yca, yca - cs[:, 2], np.zeros(len(ca))]), LEVEL)
        out[fam + '_raw'] = (vs[:, 1], np.maximum(0, vs[:, 0]), vs[:, 2])
        out[fam + '_cqr'] = (vs[:, 1], np.maximum(0, vs[:, 0] - corr), vs[:, 2] + corr)
    # point models of the pilot (fit on the whole fitting set, as in run_baselines)
    pts = {}
    for name, numeric, arm in [('baseline_ridge', ['age', 'hr', 'her2', 'y0'], True),
                               ('early_ridge_with_arm', ['age', 'hr', 'her2', 'y0', 'y1', 'early_days'], True)]:
        m = GridSearchCV(baseline_pipeline(numeric, arm), {'ridge__alpha': BCFG['ridge_alphas']}, scoring='neg_mean_absolute_error',
                         cv=GroupKFold(n_splits=BCFG['inner_folds']), n_jobs=1, error_score='raise').fit(fit, fit.y3.to_numpy(), groups=g)
        pts[name] = np.maximum(0, m.predict(test))
    rows = []
    y = test.y3.to_numpy()
    for m, (p, lo, hi) in out.items():
        for j in range(len(test)):
            rows.append(dict(canonical_patient_key=test.canonical_patient_key.iloc[j], site_id=test.site_id_T0.iloc[j], method=m,
                             observed_y3=y[j], y1=test.y1.iloc[j], point_prediction=p[j], lower=lo[j], upper=hi[j]))
    rows = pd.DataFrame(rows)
    rows['covered'] = (rows.observed_y3 >= rows.lower) & (rows.observed_y3 <= rows.upper)
    rows['interval_score'] = (rows.upper - rows.lower) + 20 * np.maximum(rows.lower - rows.observed_y3, 0) + 20 * np.maximum(rows.observed_y3 - rows.upper, 0)
    point = pd.DataFrame(dict(canonical_patient_key=test.canonical_patient_key.to_numpy(), site_id=test.site_id_T0.to_numpy(), observed_y3=y, y1=test.y1.to_numpy(),
                              ridge_prediction=rval, learned_scale=sval, baseline_ridge=pts['baseline_ridge'], early_ridge_with_arm=pts['early_ridge_with_arm'],
                              tie_hash=stable_hashes(test.canonical_patient_key, 'tbme-uq-tie:')))
    return rows, point, dict(ridge_alpha=alpha, n_proper=len(tr), n_calibration=len(ca), calibration_sites=list(cal_sites), n_test=len(test))


def signflip(d, n=100_000, seed=SEED):
    d = np.asarray(d, float); rng = np.random.default_rng(seed); obs = abs(d.mean()); hits = 0
    for start in range(0, n, 10_000):
        s = rng.choice([-1.0, 1.0], size=(min(10_000, n - start), len(d)))
        hits += int((np.abs((s * d).mean(axis=1)) >= obs - 1e-15).sum())
    return (hits + 1) / (n + 1)


def pboot(d, n=2000, seed=SEED):
    rng = np.random.default_rng(seed); d = np.asarray(d, float)
    m = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(n)]
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]


def mcnemar(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool); x, y = int((a & ~b).sum()), int((~a & b).sum())
    return dict(a_only=x, b_only=y, p=float(binomtest(min(x, y), x + y, .5).pvalue) if x + y else 1.0)


def cp(k, n):
    r = binomtest(k, n).proportion_ci(method='exact'); return [float(r.low), float(r.high)]


def aurc(err, score, tie):
    order = np.lexsort((tie.astype(np.uint64), score)); e = err[order]
    vals = [e[:int(np.ceil(f * len(e)))].mean() for f in RETENTIONS]
    return float(np.mean([(vals[i] + vals[i + 1]) / 2 for i in range(len(vals) - 1)]))


def statistics(rows, point, q_boundary):
    p = rows.pivot(index='canonical_patient_key', columns='method')
    cq, by = 'linear_quantile_cqr', 'bayesian_raw'
    d = p['interval_score'][cq] - p['interval_score'][by]
    res = dict(n=len(d), primary=dict(contrast='IS(linear_quantile_cqr) - IS(bayesian_raw)', mean_difference=float(d.mean()),
                                      bootstrap95=pboot(d), p_signflip=signflip(d)))
    covc, covb = p['covered'][cq].astype(bool), p['covered'][by].astype(bool)
    s1 = mcnemar(covc, covb) | dict(coverage_cqr=float(covc.mean()), ci_cqr=cp(int(covc.sum()), len(covc)),
                                     coverage_bayes=float(covb.mean()), ci_bayes=cp(int(covb.sum()), len(covb)))
    y1 = p['y1'][cq]; big = y1 > q_boundary
    s2 = mcnemar(covc[big], covb[big]) | dict(n=int(big.sum()), coverage_cqr=float(covc[big].mean()) if big.any() else None,
                                               coverage_bayes=float(covb[big].mean()) if big.any() else None)
    pt = point.set_index('canonical_patient_key').loc[d.index]
    dm = np.abs(pt.observed_y3 - pt.early_ridge_with_arm) - np.abs(pt.observed_y3 - pt.baseline_ridge)
    s3 = dict(mean_abs_error_difference_early_minus_baseline=float(dm.mean()), bootstrap95=pboot(dm), p=signflip(dm))
    zero = pt.observed_y3.eq(0)
    s4 = dict(n=int(zero.sum()), mean_difference=float(d[zero].mean()) if zero.any() else None)
    if zero.sum() >= 10: s4['p'] = signflip(d[zero])
    raw = [s1['p'], s2['p'], s3['p']] + ([s4['p']] if 'p' in s4 else [])
    order = np.argsort(raw); holm = np.empty(len(raw)); running = 0
    for rank, i in enumerate(order):
        running = max(running, min(1, (len(raw) - rank) * raw[i])); holm[i] = running
    for s, h in zip([s1, s2, s3, s4], holm): s['p_holm'] = float(h)
    res.update(S1=s1, S2=s2, S3=s3, S4=s4)
    met = rows.groupby('method').agg(coverage=('covered', 'mean'), mean_width=('upper', lambda x: 0), interval_score=('interval_score', 'mean'))
    met['mean_width'] = rows.assign(w=rows.upper - rows.lower).groupby('method').w.mean()
    met['mae'] = rows.assign(e=(rows.observed_y3 - rows.point_prediction).abs()).groupby('method').e.mean()
    res['all_methods'] = met.reset_index().to_dict('records')
    res['per_center'] = rows[rows.method.isin([cq, by])].groupby(['site_id', 'method']).agg(n=('covered', 'size'), coverage=('covered', 'mean'), interval_score=('interval_score', 'mean')).reset_index().to_dict('records')
    err = np.abs(point.observed_y3 - point.ridge_prediction).to_numpy()
    res['aurc'] = dict(learned_scale=aurc(err, point.learned_scale.to_numpy(), point.tie_hash.to_numpy()),
                       early_volume=aurc(err, point.y1.to_numpy(), point.tie_hash.to_numpy()), full_mae=float(err.mean()))
    res['T3_zero_coverage'] = {m: float(p['covered'][m][zero.values].mean()) if zero.any() else None for m in [cq, by]}
    return res


def load_patients():
    part = pd.read_csv(B / 'baseline_results/partition_manifest.csv')
    allp = pd.read_parquet(B / 'cohort/patients.parquet')
    folds = pd.read_csv(B / 'baseline_results/development_oof_predictions.csv', usecols=['canonical_patient_key', 'outer_fold'])
    dev = prepare(allp[allp.canonical_patient_key.isin(part.loc[part.role.eq('development'), 'canonical_patient_key'])].merge(folds, on='canonical_patient_key', validate='one_to_one'))
    return part, allp, dev


def dry_run():
    O.mkdir(exist_ok=True)
    _, _, dev = load_patients(); assert len(dev) == 544
    fit, test = dev[dev.outer_fold.ne(0)].reset_index(drop=True), dev[dev.outer_fold.eq(0)].reset_index(drop=True)
    cal = calibration_options(dev[dev.outer_fold.ne(0)], 0, CFG)[0]
    rows, point, info = fit_predict(fit, test, cal)
    ref = pd.concat([pd.read_csv(B / 'uncertainty_v1/prediction_intervals.csv').query('repetition == 0 and outer_fold == 0 and nominal_coverage == 0.9'),
                     pd.read_csv(B / 'quantile_v2/prediction_intervals90.csv').query('repetition == 0 and outer_fold == 0')])
    m = rows.merge(ref[['canonical_patient_key', 'method', 'lower', 'upper', 'point_prediction']], on=['canonical_patient_key', 'method'], suffixes=('', '_ref'))
    assert len(m) == len(rows), (len(m), len(rows))
    diff = float(np.max(np.abs(m[['lower', 'upper', 'point_prediction']].to_numpy() - m[['lower_ref', 'upper_ref', 'point_prediction_ref']].to_numpy())))
    oof = pd.read_csv(B / 'baseline_results/development_oof_predictions.csv').set_index('canonical_patient_key').loc[point.canonical_patient_key]
    pdiff = float(np.max(np.abs(oof[['pred_baseline_ridge', 'pred_early_ridge_with_arm']].to_numpy() - point[['baseline_ridge', 'early_ridge_with_arm']].to_numpy())))
    q = float(np.quantile(dev[dev.outer_fold.ne(0)].y1, .75))
    stats = statistics(rows, point, q)
    out = dict(mode='dry_run_development_fold0', info=info, max_abs_diff_intervals_vs_frozen=diff, max_abs_diff_points_vs_frozen=pdiff,
               reproduction_pass=bool(diff < 1e-8 and pdiff < 1e-8), statistics_exercise=stats, reserved_read=False)
    (O / 'dry_run.json').write_text(json.dumps(out, indent=2, default=float), encoding='utf-8')
    print(json.dumps({k: v for k, v in out.items() if k != 'statistics_exercise'}, indent=1, default=float))
    print(json.dumps(stats['primary'] | {'S1_p': stats['S1']['p'], 'S3_p': stats['S3']['p']}, default=float))


def execute():
    fz = O / 'freeze.json'
    assert fz.exists(), 'protocol not frozen'
    freeze = json.loads(fz.read_text(encoding='utf-8'))
    assert all(sha(B / p) == h for p, h in freeze['hashes'].items()), 'frozen inputs changed'
    out = O / 'confirmation_result.json'
    assert not out.exists() and not (O / 'confirmation_rows.csv').exists(), 'confirmation already executed'
    part, allp, dev = load_patients()
    reserved_ids = part.loc[part.role.eq('confirmation_reserved_not_scored'), 'canonical_patient_key']
    res = prepare(allp[allp.canonical_patient_key.isin(reserved_ids)]); assert len(res) == 148
    cal = calibration_options(dev, 'final', CFG)[0]
    rows, point, info = fit_predict(dev, res, cal)
    rows.to_csv(O / 'confirmation_rows.csv', index=False); point.to_csv(O / 'confirmation_points.csv', index=False)
    stats = statistics(rows, point, float(np.quantile(dev.y1, .75)))
    out.write_text(json.dumps(dict(mode='confirmation', info=info, statistics=stats), indent=2, default=float), encoding='utf-8')
    print(json.dumps(stats['primary'], default=float))


if __name__ == '__main__':
    if '--dry-run' in sys.argv: dry_run()
    elif '--execute' in sys.argv: execute()
    else: print(__doc__)
