"""Post-result development evaluation of established quantile baselines."""
import os
os.environ['OMP_NUM_THREADS']='2'
os.environ['OPENBLAS_NUM_THREADS']='2'
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,sys
import numpy as np
import pandas as pd
import sklearn
from sklearn.base import clone
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import QuantileRegressor
from sklearn.metrics import mean_pinball_loss
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from uq_methods_v1 import preprocessor,calibration_quantile,selective_curves,area_from_curve

BASE=Path(__file__).resolve().parent
OUT=BASE/'quantile_v2'
QUANTILES=[.05,.5,.95]
RETENTIONS=np.arange(.5,1.001,.05).round(2).tolist()

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def model(family,q,alpha=None):
    estimator=(QuantileRegressor(quantile=q,alpha=alpha,solver='highs') if family=='linear_quantile'
        else HistGradientBoostingRegressor(loss='quantile',quantile=q,learning_rate=.05,max_iter=150,
             max_leaf_nodes=7,min_samples_leaf=20,l2_regularization=10,early_stopping=False,random_state=27102027))
    return Pipeline([('features',preprocessor()),('regressor',estimator)])

def fit_quantiles(family,x,y,centers,xcal,xval):
    predictions_cal=[];predictions_val=[];tuning=[]
    for q in QUANTILES:
        alpha=None
        if family=='linear_quantile':
            candidates=[]
            for a in [.001,.01,.1]:
                losses=[]
                for tr,va in GroupKFold(3).split(x,y,centers):
                    m=model(family,q,a).fit(x.iloc[tr],y[tr])
                    losses.append(mean_pinball_loss(y[va],m.predict(x.iloc[va]),alpha=q))
                candidates.append((float(np.mean(losses)),a))
            best,alpha=min(candidates)
            tuning.append({'quantile':q,'alpha':alpha,'inner_mean_pinball_loss':best,
                           'candidates':[{'alpha':a,'loss':loss} for loss,a in candidates]})
        m=model(family,q,alpha).fit(x,y)
        predictions_cal.append(m.predict(xcal));predictions_val.append(m.predict(xval))
    return np.column_stack(predictions_cal),np.column_stack(predictions_val),tuning

def metric(g):
    y=g.observed_y3.to_numpy();lo=g.lower.to_numpy();hi=g.upper.to_numpy()
    width=hi-lo
    return {'n':len(g),'coverage':float(((lo<=y)&(y<=hi)).mean()),'mean_width':float(width.mean()),
        'mean_interval_score':float((width+20*np.maximum(lo-y,0)+20*np.maximum(y-hi,0)).mean()),
        'point_mae':float(np.abs(y-g.point_prediction.to_numpy()).mean())}

def balanced_curves(frame,scores):
    rows=[]
    for f in RETENTIONS:
        retained={s:[] for s in scores};expected_error=0;count=0
        for _,cell in frame.groupby(['outer_fold','size_quartile']):
            k=int(np.ceil(f*len(cell)));count+=k
            expected_error+=k*cell.ridge_abs_error.mean()
            for s in scores:
                order=np.lexsort((cell.tie_hash.to_numpy(dtype=np.uint64),cell['score_'+s].to_numpy()))
                retained[s].extend(cell.ridge_abs_error.to_numpy()[order[:k]])
        for s in scores:
            rows.append({'score':s,'requested_retention':f,'actual_retained':count,
                         'actual_retention':count/len(frame),'mae_log1p_ftv':float(np.mean(retained[s]))})
        rows.append({'score':'expected_random_within_strata','requested_retention':f,'actual_retained':count,
                     'actual_retention':count/len(frame),'mae_log1p_ftv':float(expected_error/count)})
    return rows

def main():
    OUT.mkdir(exist_ok=True)
    v1=json.loads((BASE/'uncertainty_v1/protocol_freeze.json').read_text(encoding='utf-8'))
    assert all(sha(BASE/p)==h for p,h in v1['hashes'].items())
    reserve=pd.read_csv(BASE/'baseline_results/partition_manifest.csv')
    ids=set(reserve[reserve.role.eq('development')].canonical_patient_key)
    reserved=set(reserve[reserve.role.eq('confirmation_reserved_not_scored')].canonical_patient_key)
    dev=pd.read_parquet(BASE/'cohort/patients.parquet')
    dev=dev[dev.canonical_patient_key.isin(ids)].copy().sort_values('canonical_patient_key').set_index('canonical_patient_key')
    assert len(dev)==544 and not set(dev.index)&reserved
    dev['y0']=np.log1p(dev.ftv_pe_ml_T0);dev['y1']=np.log1p(dev.ftv_pe_ml_T1)
    dev['age']=pd.to_numeric(dev.age_at_screening,errors='coerce')
    dev['early_days']=dev.elapsed_days_from_T0_shifted_dates_T1
    roles=pd.read_csv(BASE/'uncertainty_v1/role_manifest.csv')
    previous=pd.read_csv(BASE/'uncertainty_v1/development_predictions.csv')
    groups=pd.read_csv(BASE/'uncertainty_v1/size_followup/validation_size_groups.csv')
    inputs=[Path(__file__),BASE/'QUANTILE_COMPARATORS_V2.md',BASE/'uq_methods_v1.py',
      BASE/'cohort/patients.parquet',BASE/'baseline_results/partition_manifest.csv',
      BASE/'uncertainty_v1/protocol_freeze.json',BASE/'uncertainty_v1/verification.json',
      BASE/'uncertainty_v1/role_manifest.csv',BASE/'uncertainty_v1/development_predictions.csv',
      BASE/'uncertainty_v1/size_followup/validation_size_groups.csv']
    frozen={'created_utc':datetime.now(timezone.utc).isoformat(),'hashes':{str(p.relative_to(BASE)):sha(p) for p in inputs},
      'post_result_development_extension':True,'confirmation_scored':False,'new_method':False,
      'versions':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'sklearn':sklearn.__version__}}
    fp=OUT/'protocol_freeze.json'
    if fp.exists():assert json.loads(fp.read_text(encoding='utf-8'))['hashes']==frozen['hashes']
    else:fp.write_text(json.dumps(frozen,indent=2),encoding='utf-8')
    intervals=[];predictions=[];settings=[];calrecords=[]
    for (rep,fold),role in roles.groupby(['repetition','outer_fold']):
        assert role.groupby('site_id').role.nunique().max()==1
        subset={name:dev.loc[g.canonical_patient_key] for name,g in role.groupby('role')}
        tr=subset['proper_training'];ca=subset['calibration'];va=subset['validation']
        ytr=np.log1p(tr.ftv_pe_ml_T3.to_numpy());yca=np.log1p(ca.ftv_pe_ml_T3.to_numpy());yva=np.log1p(va.ftv_pe_ml_T3.to_numpy())
        common=previous[previous.repetition.eq(rep)&previous.outer_fold.eq(fold)].set_index('canonical_patient_key').loc[va.index]
        quart=groups[groups.repetition.eq(rep)].set_index('canonical_patient_key').loc[va.index,'size_quartile'].to_numpy()
        assert np.allclose(common.observed_y3,yva)
        scores={}
        for family in ['linear_quantile','hist_quantile']:
            calraw,valraw,tuning=fit_quantiles(family,tr,ytr,tr.site_id_T0.to_numpy(),ca,va)
            calsorted=np.maximum(0,np.sort(calraw,axis=1));valsorted=np.maximum(0,np.sort(valraw,axis=1))
            nonconformity=np.maximum.reduce([calsorted[:,0]-yca,yca-calsorted[:,2],np.zeros(len(ca))])
            correction=calibration_quantile(nonconformity,.9)
            scores[family+'_width']=valsorted[:,2]-valsorted[:,0]
            for j,key in enumerate(va.index):
                for calibrated in [False,True]:
                    correction_used=correction if calibrated else 0.
                    intervals.append({'repetition':rep,'outer_fold':fold,'canonical_patient_key':key,
                        'site_id':str(va.loc[key,'site_id_T0']),'size_quartile':int(quart[j]),
                        'method':family+('_cqr' if calibrated else '_raw'),'nominal_coverage':.9,
                        'observed_y3':yva[j],'point_prediction':valsorted[j,1],
                        'raw_q05':valraw[j,0],'raw_q50':valraw[j,1],'raw_q95':valraw[j,2],
                        'base_lower':valsorted[j,0],'base_upper':valsorted[j,2],
                        'calibration_correction':correction_used,'lower':max(0,valsorted[j,0]-correction_used),
                        'upper':valsorted[j,2]+correction_used})
            for j,key in enumerate(ca.index):
                calrecords.append({'repetition':rep,'outer_fold':fold,'family':family,'canonical_patient_key':key,
                    'observed_y3':yca[j],'raw_q05':calraw[j,0],'raw_q50':calraw[j,1],'raw_q95':calraw[j,2],
                    'base_lower':calsorted[j,0],'base_upper':calsorted[j,2],'nonconformity':nonconformity[j],
                    'correction':correction,'order_statistic':int(np.ceil((len(ca)+1)*.9))})
            settings.append({'repetition':int(rep),'outer_fold':int(fold),'family':family,
                'proper_n':len(tr),'calibration_n':len(ca),'validation_n':len(va),
                'validation_crossed_before_rearrangement':int((np.diff(valraw,axis=1)<0).any(axis=1).sum()),
                'calibration_crossed_before_rearrangement':int((np.diff(calraw,axis=1)<0).any(axis=1).sum()),
                'calibration_correction':correction,'tuning':tuning})
        for j,key in enumerate(va.index):
            r=common.loc[key].to_dict();r['canonical_patient_key']=key;r['size_quartile']=int(quart[j])
            for name,values in scores.items():r['score_'+name]=values[j]
            predictions.append(r)
        pd.DataFrame(intervals).to_csv(OUT/'prediction_intervals90.csv',index=False)
        pd.DataFrame(predictions).to_csv(OUT/'development_predictions.csv',index=False)
        (OUT/'fit_settings.json').write_text(json.dumps(settings,indent=2),encoding='utf-8')
        print(json.dumps({'repetition':int(rep),'fold':int(fold),'quantile_models_complete':True,'confirmation_scored':False}),flush=True)
    bands=pd.DataFrame(intervals);pred=pd.DataFrame(predictions)
    pd.DataFrame(calrecords).to_csv(OUT/'calibration_scores.csv',index=False)
    for filename,cols in [('interval_metrics90.csv',['repetition','method']),
                          ('size_quartile_metrics90.csv',['repetition','method','size_quartile']),
                          ('center_metrics90.csv',['repetition','method','site_id'])]:
        rows=[]
        for keys,g in bands.groupby(cols):rows.append(dict(zip(cols,keys))|metric(g))
        pd.DataFrame(rows).to_csv(OUT/filename,index=False)
    scores=['learned_scale','early_ftv','bootstrap_sd','bayesian_sd','linear_quantile_width','hist_quantile_width','random']
    curves=[];balanced=[];areas=[]
    for rep,g in pred.groupby('repetition'):
        raw=selective_curves(g,RETENTIONS,scores=scores);bal=balanced_curves(g,scores)
        curves.extend([{'repetition':rep}|r for r in raw]);balanced.extend([{'repetition':rep}|r for r in bal])
        for name in scores:
            areas.append({'repetition':rep,'score':name,'ordinary_aurc':area_from_curve(raw,name),
                          'size_balanced_aurc':area_from_curve(bal,name)})
        areas.append({'repetition':rep,'score':'expected_random_within_strata','ordinary_aurc':float(g.ridge_abs_error.mean()),
                      'size_balanced_aurc':area_from_curve(bal,'expected_random_within_strata')})
    pd.DataFrame(curves).to_csv(OUT/'selective_curves.csv',index=False)
    pd.DataFrame(balanced).to_csv(OUT/'size_balanced_selective_curves.csv',index=False)
    pd.DataFrame(areas).to_csv(OUT/'selective_areas.csv',index=False)
    summary={'finished_utc':datetime.now(timezone.utc).isoformat(),'post_result_development_extension':True,
             'unique_development_patients':544,'prediction_rows_including_repetitions':len(pred),
             'reserved_not_scored':148,'confirmation_scored':False,'new_method':False,
             'primary_metrics':pd.read_csv(OUT/'interval_metrics90.csv').query('repetition == 0').to_dict('records')}
    (OUT/'execution_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
