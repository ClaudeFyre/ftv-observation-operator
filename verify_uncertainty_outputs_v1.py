"""Independent checks of saved roles, predictions and interval calculations."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parent
OUT=BASE/'uncertainty_v1'


def main():
    freeze=json.loads((OUT/'protocol_freeze.json').read_text(encoding='utf-8'))
    assert all(hashlib.sha256((BASE/name).read_bytes()).hexdigest()==digest for name,digest in freeze['hashes'].items())
    original=pd.read_csv(BASE/'baseline_results/partition_manifest.csv')
    withheld=set(original[original.role.eq('confirmation_reserved_not_scored')].canonical_patient_key)
    development=set(original[original.role.eq('development')].canonical_patient_key)
    roles=pd.read_csv(OUT/'role_manifest.csv');pred=pd.read_csv(OUT/'development_predictions.csv')
    bands=pd.read_csv(OUT/'prediction_intervals.csv');metrics=pd.read_csv(OUT/'interval_metrics.csv')
    assert not withheld&set(pred.canonical_patient_key)
    assert not withheld&set(roles.canonical_patient_key)
    assert roles.groupby(['repetition','outer_fold','site_id']).role.nunique().max()==1
    for rep,g in pred.groupby('repetition'):
        assert g.canonical_patient_key.is_unique and set(g.canonical_patient_key)==development
        assert g.groupby('site_id_T0').outer_fold.nunique().max()==1
        actual=roles[roles.repetition.eq(rep)&roles.role.eq('validation')]
        assert set(zip(g.canonical_patient_key,g.outer_fold))==set(zip(actual.canonical_patient_key,actual.outer_fold))
    assert (pred.score_bayesian_sd>pred.bayesian_latent_mean_sd).all()
    assert (bands.lower>=0).all() and (bands.upper>=bands.lower).all()
    assert np.isfinite(bands.observed_y3).all()
    for _,row in metrics.iterrows():
        g=bands[bands.repetition.eq(row.repetition)&bands.method.eq(row.method)&bands.nominal_coverage.eq(row.nominal_coverage)]
        inside=(g.observed_y3.ge(g.lower)&g.observed_y3.le(g.upper)).to_numpy()
        assert len(g)==row.n
        assert abs(inside.mean()-row.coverage)<1e-12
        assert abs(np.mean(np.abs(g.observed_y3-g.point_prediction))-row.point_mae)<1e-12
        assert np.isclose(np.mean(g.upper-g.lower),row.mean_width,equal_nan=True)
        alpha=1-row.nominal_coverage
        score=(g.upper-g.lower)+2/alpha*np.where(g.observed_y3<g.lower,g.lower-g.observed_y3,0)+2/alpha*np.where(g.observed_y3>g.upper,g.observed_y3-g.upper,0)
        assert np.isclose(score.mean(),row.mean_interval_score,equal_nan=True)
    wide=bands.pivot(index=['repetition','canonical_patient_key','method'],columns='nominal_coverage',values=['lower','upper'])
    assert (wide[('lower',.8)]>=wide[('lower',.9)]-1e-12).all()
    assert (wide[('lower',.9)]>=wide[('lower',.95)]-1e-12).all()
    assert (wide[('upper',.8)]<=wide[('upper',.9)]+1e-12).all()
    assert (wide[('upper',.9)]<=wide[('upper',.95)]+1e-12).all()
    curves=pd.read_csv(OUT/'selective_curves.csv')
    for rep,g in pred.groupby('repetition'):
        full=curves[curves.repetition.eq(rep)&curves.requested_retention.eq(1)]
        assert np.allclose(full.mae_log1p_ftv,g.ridge_abs_error.mean())
        assert curves[curves.repetition.eq(rep)&~curves.score.eq('expected_random')].groupby('requested_retention').actual_retained.nunique().max()==1
    result={'all_frozen_hashes_match':True,'development_patients_per_repetition':len(development),
            'reserved_patients_absent':len(withheld),'site_roles_disjoint':True,'one_validation_prediction_per_patient_per_repetition':True,
            'posterior_future_sd_exceeds_mean_sd':True,'interval_nesting_verified':True,
            'saved_coverage_width_and_interval_scores_reconciled':True,'equal_retained_counts_across_scores':True,
            'all_full_retention_risks_match_common_forecaster':True,'confirmation_scored':False}
    (OUT/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
