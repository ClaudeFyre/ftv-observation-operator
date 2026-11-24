"""Independent reconciliation of saved post-result quantile evaluation outputs."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd

B=Path(__file__).resolve().parent;O=B/'quantile_v2'

def main():
    freeze=json.loads((O/'protocol_freeze.json').read_text(encoding='utf-8'))
    assert all(hashlib.sha256((B/p).read_bytes()).hexdigest()==h for p,h in freeze['hashes'].items())
    part=pd.read_csv(B/'baseline_results/partition_manifest.csv')
    development=set(part[part.role.eq('development')].canonical_patient_key)
    reserve=set(part[part.role.eq('confirmation_reserved_not_scored')].canonical_patient_key)
    pred=pd.read_csv(O/'development_predictions.csv');bands=pd.read_csv(O/'prediction_intervals90.csv')
    cal=pd.read_csv(O/'calibration_scores.csv');roles=pd.read_csv(B/'uncertainty_v1/role_manifest.csv')
    old=pd.read_csv(B/'uncertainty_v1/development_predictions.csv')
    patients=pd.read_parquet(B/'cohort/patients.parquet').set_index('canonical_patient_key')
    assert len(pred)==1632 and len(bands)==6528
    assert not reserve&(set(pred.canonical_patient_key)|set(cal.canonical_patient_key)|set(bands.canonical_patient_key))
    assert set(pred.canonical_patient_key)==development and len(development)==544 and len(reserve)==148
    assert roles.groupby(['repetition','outer_fold','site_id']).role.nunique().max()==1
    assert pred.groupby(['repetition','canonical_patient_key']).size().eq(1).all()
    for _,g in pred.groupby('repetition'):assert len(g)==544 and set(g.canonical_patient_key)==development
    keys=['repetition','outer_fold','canonical_patient_key']
    merged=pred.merge(old,on=keys,validate='one_to_one',suffixes=('_new','_old'))
    for column in ['observed_y3','ridge_prediction','ridge_abs_error','score_learned_scale','score_early_ftv','score_bayesian_sd']:
        assert np.allclose(merged[column+'_new'],merged[column+'_old'],atol=1e-12,rtol=1e-12)
    for frame in [bands,cal]:
        truth=np.log1p(patients.loc[frame.canonical_patient_key,'ftv_pe_ml_T3'].to_numpy())
        assert np.allclose(truth,frame.observed_y3,atol=1e-12,rtol=1e-12)
        sortedq=np.clip(np.sort(frame[['raw_q05','raw_q50','raw_q95']].to_numpy(),axis=1),0,None)
        assert np.allclose(sortedq[:,0],frame.base_lower) and np.allclose(sortedq[:,2],frame.base_upper)
    for (rep,fold,family),g in cal.groupby(['repetition','outer_fold','family']):
        actualroles=roles[roles.repetition.eq(rep)&roles.outer_fold.eq(fold)]
        assert set(g.canonical_patient_key)==set(actualroles[actualroles.role.eq('calibration')].canonical_patient_key)
        raw=np.maximum.reduce([g.base_lower.to_numpy()-g.observed_y3.to_numpy(),
                              g.observed_y3.to_numpy()-g.base_upper.to_numpy(),np.zeros(len(g))])
        assert np.allclose(raw,g.nonconformity)
        k=int(np.ceil((len(g)+1)*.9));q=sorted(raw)[k-1]
        assert g.order_statistic.eq(k).all() and np.allclose(g.correction,q)
        v=bands[bands.repetition.eq(rep)&bands.outer_fold.eq(fold)&bands.method.str.startswith(family)]
        assert set(v.canonical_patient_key)==set(actualroles[actualroles.role.eq('validation')].canonical_patient_key)
        corrected=v[v.method.eq(family+'_cqr')]
        assert np.allclose(corrected.calibration_correction,q)
        assert np.allclose(corrected.lower,np.maximum(0,corrected.base_lower-q))
        assert np.allclose(corrected.upper,corrected.base_upper+q)
        rawrows=v[v.method.eq(family+'_raw')]
        assert np.allclose(rawrows.lower,rawrows.base_lower) and np.allclose(rawrows.upper,rawrows.base_upper)
    assert np.isfinite(bands[['lower','upper','point_prediction']]).all().all()
    assert bands.lower.ge(0).all() and (bands.lower<=bands.point_prediction).all() and (bands.point_prediction<=bands.upper).all()
    for filename,cols in [('interval_metrics90.csv',['repetition','method']),
                          ('size_quartile_metrics90.csv',['repetition','method','size_quartile']),
                          ('center_metrics90.csv',['repetition','method','site_id'])]:
        saved=pd.read_csv(O/filename).set_index(cols)
        for keys2,g in bands.groupby(cols):
            lo=g.lower.to_numpy();hi=g.upper.to_numpy();y=g.observed_y3.to_numpy()
            values={'n':len(g),'coverage':np.mean((lo<=y)&(y<=hi)),'mean_width':np.mean(hi-lo),
                    'mean_interval_score':np.mean(hi-lo+20*np.clip(lo-y,0,None)+20*np.clip(y-hi,0,None)),
                    'point_mae':np.mean(np.abs(g.point_prediction-y))}
            row=saved.loc[keys2]
            for c,x in values.items():assert np.isclose(row[c],x,rtol=1e-11,atol=1e-11),(filename,keys2,c)
    curves=pd.read_csv(O/'selective_curves.csv');balanced=pd.read_csv(O/'size_balanced_selective_curves.csv')
    areas=pd.read_csv(O/'selective_areas.csv').set_index(['repetition','score'])
    for rep,g in pred.groupby('repetition'):
        assert np.allclose(g.observed_y3,np.log1p(patients.loc[g.canonical_patient_key,'ftv_pe_ml_T3']))
        for family in ['linear_quantile','hist_quantile']:
            b=bands[bands.repetition.eq(rep)&bands.method.eq(family+'_raw')].set_index('canonical_patient_key').loc[g.canonical_patient_key]
            assert np.allclose(g['score_'+family+'_width'].to_numpy(),b.upper.to_numpy()-b.lower.to_numpy())
        for table,by in [(curves,['outer_fold']),(balanced,['outer_fold','size_quartile'])]:
            sub=table[table.repetition.eq(rep)]
            assert sub.groupby('requested_retention').actual_retained.nunique().eq(1).all()
            for row in sub.itertuples(index=False):
                numerator=0;count=0
                for _,cell in g.groupby(by):
                    k=int(np.ceil(row.requested_retention*len(cell)));count+=k
                    if row.score=='expected_random_within_strata':numerator+=k*cell.ridge_abs_error.mean()
                    else:
                        ordered=cell.sort_values(['score_'+row.score,'tie_hash'],kind='stable')
                        numerator+=ordered.ridge_abs_error.iloc[:k].sum()
                assert count==row.actual_retained
                assert np.isclose(numerator/count,row.mae_log1p_ftv,atol=1e-12)
            for name,h in sub.groupby('score'):
                h=h.sort_values('requested_retention')
                area=np.trapezoid(h.mae_log1p_ftv,h.requested_retention)/.5
                col='size_balanced_aurc' if len(by)==2 else 'ordinary_aurc'
                assert np.isclose(areas.loc[(rep,name),col],area,atol=1e-12)
                assert np.isclose(h.mae_log1p_ftv.iloc[-1],g.ridge_abs_error.mean(),atol=1e-12)
    status={'all_frozen_hashes_match':True,'unique_development_patients':544,'reserved_patients_absent':148,
      'site_roles_disjoint':True,'same_v1_common_ridge_forecast':True,'raw_quantile_rearrangement_reconciled':True,
      'calibration_roles_and_order_statistics_reconciled':True,'source_targets_match':True,
      'all_interval_and_subgroup_metrics_reconciled':True,'equal_retention_rankings_reconciled':True,
      'post_result_extension':True,'confirmation_scored':False,'clinical_pixel_validation_completed':False}
    (O/'verification.json').write_text(json.dumps(status,indent=2),encoding='utf-8')
    print(json.dumps(status,indent=2))

if __name__=='__main__':main()
