"""Frozen, center-grouped exploratory baseline evaluation; reserved centers never scored."""
from datetime import datetime, timezone
import hashlib
from itertools import combinations
import json
import os
from pathlib import Path
import sys
os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import numpy as np
import pandas as pd
import scipy
import sklearn
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold, GridSearchCV
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[1]
RESULTS=BASE/'baseline_results'


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def pipeline(numeric,arm):
    transforms=[('numeric',Pipeline([('impute',SimpleImputer(strategy='median')),('scale',StandardScaler())]),numeric)]
    if arm:
        transforms.append(('arm',OneHotEncoder(handle_unknown='ignore',sparse_output=False),['arm']))
    return Pipeline([('features',ColumnTransformer(transforms)),('ridge',Ridge())])


def main():
    cfgpath=BASE/'pilot_config.json';cfg=json.loads(cfgpath.read_text(encoding='utf-8'))
    source=BASE/'cohort/patients.parquet'
    allp=pd.read_parquet(source)
    p=allp[allp.visit_pilot_eligible].copy()
    assert p.canonical_patient_key.is_unique and p.site_stable_T0_T1_T3.all()
    p=p.sort_values('canonical_patient_key').reset_index(drop=True)
    counts=p.site_id_T0.value_counts()
    candidates=sorted(counts[counts.ge(cfg['confirmation_min_center_n'])].index)
    pairs=list(combinations(candidates,cfg['confirmation_center_count']))
    def order(pair):
        key='tbme-confirm-v1:'+','.join(pair)
        return (abs(sum(counts[x] for x in pair)-cfg['confirmation_target_fraction']*len(p)),hashlib.sha256(key.encode()).hexdigest())
    reserved=min(pairs,key=order)
    reserve=p.site_id_T0.isin(reserved)
    split=p[['canonical_patient_key','site_id_T0']].copy()
    split['role']=np.where(reserve,'confirmation_reserved_not_scored','development')
    RESULTS.mkdir(exist_ok=True)
    splitpath=RESULTS/'partition_manifest.csv'
    if splitpath.exists():
        old=pd.read_csv(splitpath)
        assert old.equals(split), 'Existing partition differs; do not silently change it'
    else: split.to_csv(splitpath,index=False)
    freeze={
        'frozen_utc':datetime.now(timezone.utc).isoformat(),'config_sha256':sha(cfgpath),
        'protocol_sha256':sha(BASE/'PILOT_PROTOCOL.md'),'script_sha256':sha(Path(__file__)),
        'cohort_sha256':sha(source),'partition_sha256':sha(splitpath),
        'reserved_centers':list(reserved),'reserved_patients':int(reserve.sum()),
        'development_patients':int((~reserve).sum()),'confirmation_scored':False,
        'versions':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__},
    }
    freeze_path=RESULTS/'protocol_freeze.json'
    if freeze_path.exists():
        old=json.loads(freeze_path.read_text(encoding='utf-8'))
        assert all(old[k]==freeze[k] for k in ['config_sha256','protocol_sha256','script_sha256','cohort_sha256','partition_sha256']), 'Frozen inputs/code changed; record a new protocol version'
    else: freeze_path.write_text(json.dumps(freeze,indent=2),encoding='utf-8')
    # Exclude reserved rows before transforming targets or assembling model inputs.
    dev=p.loc[~reserve].copy().reset_index(drop=True)
    dev['y0']=np.log1p(dev.ftv_pe_ml_T0);dev['y1']=np.log1p(dev.ftv_pe_ml_T1)
    dev['age']=pd.to_numeric(dev.age_at_screening,errors='coerce')
    dev['early_days']=dev.elapsed_days_from_T0_shifted_dates_T1
    y=np.log1p(dev.ftv_pe_ml_T3.to_numpy())
    groups=dev.site_id_T0.to_numpy()
    predictions={name:np.full(len(dev),np.nan) for name in cfg['models']}
    folds=np.full(len(dev),-1);fits=[]
    outer=GroupKFold(n_splits=cfg['outer_folds'])
    for fold,(tr,te) in enumerate(outer.split(dev,y,groups)):
        assert not set(groups[tr])&set(groups[te])
        folds[te]=fold
        dtest=dev.iloc[te]
        predictions['persistence'][te]=dtest.y1
        predictions['one_change_continuation'][te]=np.maximum(0,2*dtest.y1-dtest.y0)
        horizon=float(dev.iloc[tr].elapsed_days_from_T0_shifted_dates_T3.median())
        good=dtest.early_days.gt(0)&dtest.early_days.notna()
        temporal=dtest.y1.copy()
        temporal.loc[good]=np.maximum(0,dtest.loc[good,'y1']+(horizon-dtest.loc[good,'early_days'])*(dtest.loc[good,'y1']-dtest.loc[good,'y0'])/dtest.loc[good,'early_days'])
        predictions['temporal_line'][te]=temporal
        for name,numeric,arm in [
            ('baseline_ridge',['age','hr','her2','y0'],True),
            ('early_ridge_no_arm',['age','hr','her2','y0','y1','early_days'],False),
            ('early_ridge_with_arm',['age','hr','her2','y0','y1','early_days'],True),
        ]:
            model=GridSearchCV(pipeline(numeric,arm),{'ridge__alpha':cfg['ridge_alphas']},
                               scoring='neg_mean_absolute_error',cv=GroupKFold(n_splits=cfg['inner_folds']),n_jobs=1,error_score='raise')
            model.fit(dev.iloc[tr],y[tr],groups=groups[tr])
            predictions[name][te]=np.maximum(0,model.predict(dtest))
            fits.append({'outer_fold':fold,'model':name,'training_n':len(tr),'validation_n':len(te),
                         'train_centers':len(set(groups[tr])),'validation_centers':len(set(groups[te])),
                         'alpha':model.best_params_['ridge__alpha'],'nominal_T3_horizon_from_training_days':horizon})
        print(json.dumps({'fold':fold,'development_validation_n':len(te),'reserved_scored':False}),flush=True)
    pred=dev[['canonical_patient_key','site_id_T0']].copy();pred['outer_fold']=folds;pred['observed_y3']=y
    errors={};metrics=[]
    for name,values in predictions.items():
        assert np.isfinite(values).all() and (values>=0).all()
        pred['pred_'+name]=values;errors[name]=np.abs(y-values)
        metrics.append({'model':name,'development_patients':len(dev),'centers':len(set(groups)),
                        'mae_log1p_ftv':float(errors[name].mean()),'median_absolute_error_log1p_ftv':float(np.median(errors[name])),
                        'evaluation':'center-grouped out-of-fold development only'})
    assert (folds>=0).all()
    pred.to_csv(RESULTS/'development_oof_predictions.csv',index=False)
    pd.DataFrame(metrics).to_csv(RESULTS/'development_metrics.csv',index=False)
    pd.DataFrame(fits).to_csv(RESULTS/'fold_fit_settings.csv',index=False)
    centers=np.unique(groups);rng=np.random.default_rng(cfg['seed']);comparisons=[]
    for left,right in cfg['primary_diagnostic_contrasts']:
        delta=errors[left]-errors[right]
        draws=[]
        for _ in range(cfg['bootstrap_centers']):
            sampled=rng.choice(centers,size=len(centers),replace=True)
            idx=np.concatenate([np.flatnonzero(groups==g) for g in sampled])
            draws.append(float(delta[idx].mean()))
        comparisons.append({'left':left,'right':right,'mae_difference_left_minus_right':float(delta.mean()),
                            'cluster_bootstrap_95_low':float(np.quantile(draws,.025)),
                            'cluster_bootstrap_95_high':float(np.quantile(draws,.975)),
                            'interpretation':'exploratory development comparison; lower favors left'})
    (RESULTS/'development_comparisons.json').write_text(json.dumps(comparisons,indent=2),encoding='utf-8')
    freeze['finished_utc']=datetime.now(timezone.utc).isoformat()
    freeze['all_development_predictions_finite']=True
    (RESULTS/'execution_summary.json').write_text(json.dumps(freeze,indent=2),encoding='utf-8')
    print(json.dumps({'development_patients':len(dev),'reserved_patients':int(reserve.sum()),
                      'metrics':metrics,'comparisons':comparisons,'confirmation_scored':False},indent=2))


if __name__=='__main__': main()
