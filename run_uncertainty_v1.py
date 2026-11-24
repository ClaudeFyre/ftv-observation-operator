"""Frozen development-only uncertainty evaluation with disjoint center calibration."""
import os
os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm,t
import sklearn
from sklearn.base import clone
from sklearn.model_selection import GroupKFold
from sklearn.neighbors import NearestNeighbors
from uq_methods_v1 import (SCORES,preprocessor,ridge_pipeline,fit_ridge,calibration_options,
                           calibration_quantile,fit_centered_bayes,centered_bayes_predict,
                           ols_state,ols_predict,stable_hashes,selective_curves,area_from_curve)

BASE=Path(__file__).resolve().parent
OUT=BASE/'uncertainty_v1'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def quality_audit(dev_ids):
    v=pd.read_parquet(BASE/'cohort/visits.parquet')
    v=v[v.canonical_patient_key.isin(dev_ids)].copy()
    out={'development_patient_count':len(dev_ids),'scans_including_available_T2':len(v),
         'FTV_SER_exceeds_FTV_PE':int((v.ftv_ser_ml>v.ftv_pe_ml+1e-6).sum()),
         'negative_or_nonfinite_FTV_PE':int((v.ftv_pe_ml.lt(0)|~np.isfinite(v.ftv_pe_ml)).sum()),
         'manufacturer_string_change_patients':int(v.groupby('canonical_patient_key').manufacturer.nunique().gt(1).sum()),
         'field_strength_change_patients':int(v.groupby('canonical_patient_key').field_strength_t.nunique().gt(1).sum()),
         'zero_FTV_PE_by_visit':{k:int(x.ftv_pe_ml.eq(0).sum()) for k,x in v.groupby('visit')},
         'duplicate_source_patient_visit_rows':int(v.duplicated(['canonical_patient_key','visit']).sum()),
         'additional_exclusions':0,'pixel_QC_performed':False}
    flagged=[]
    for key,g in v.groupby('canonical_patient_key'):
        if g.manufacturer.nunique()>1:
            flagged.append({'canonical_patient_key':key,'manufacturers':' | '.join(sorted(g.manufacturer.unique())),
                            'interpretation':'string discrepancy only; no assumption of actual scanner change'})
    pd.DataFrame(flagged).to_csv(OUT/'manufacturer_review_flags.csv',index=False)
    (OUT/'measurement_quality_audit.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
    return out


def interval_row_metrics(g):
    y=g.observed_y3.to_numpy();lo=g.lower.to_numpy();hi=g.upper.to_numpy()
    coverage=float(((y>=lo)&(y<=hi)).mean());width=hi-lo;alpha=1-float(g.nominal_coverage.iloc[0])
    score=width+2/alpha*np.maximum(lo-y,0)+2/alpha*np.maximum(y-hi,0)
    finite=np.isfinite(width)
    return {'n':len(g),'coverage':coverage,'mean_width':float(width.mean()),'median_width':float(np.median(width)),
            'infinite_interval_fraction':float((~finite).mean()),
            'finite_interval_mean_width':float(width[finite].mean()) if finite.any() else np.nan,
            'mean_interval_score':float(score.mean()),'point_mae':float(np.abs(y-g.point_prediction.to_numpy()).mean())}


def main():
    OUT.mkdir(exist_ok=True)
    cfgpath=BASE/'uncertainty_config_v1.json';cfg=json.loads(cfgpath.read_text(encoding='utf-8'))
    reservepath=BASE/'baseline_results/partition_manifest.csv'
    original=pd.read_csv(reservepath)
    reserve=set(original[original.role.eq('confirmation_reserved_not_scored')].canonical_patient_key)
    ids=set(original[original.role.eq('development')].canonical_patient_key)
    allp=pd.read_parquet(BASE/'cohort/patients.parquet')
    dev=allp[allp.canonical_patient_key.isin(ids)].copy().sort_values('canonical_patient_key').reset_index(drop=True)
    oldfolds=pd.read_csv(BASE/'baseline_results/development_oof_predictions.csv',usecols=['canonical_patient_key','outer_fold'])
    dev=dev.merge(oldfolds,on='canonical_patient_key',validate='one_to_one')
    assert len(dev)==544 and not reserve&set(dev.canonical_patient_key)
    roles=[];calsets={}
    for fold in range(cfg['outer_folds']):
        options=calibration_options(dev[dev.outer_fold.ne(fold)],fold,cfg)
        for rep,sites in enumerate(options):
            calsets[(rep,fold)]=sites
            for _,r in dev.iterrows():
                role='validation' if r.outer_fold==fold else ('calibration' if r.site_id_T0 in sites else 'proper_training')
                roles.append({'repetition':rep,'outer_fold':fold,'canonical_patient_key':r.canonical_patient_key,
                              'site_id':r.site_id_T0,'role':role})
    roles=pd.DataFrame(roles)
    assert roles.groupby(['repetition','outer_fold','site_id']).role.nunique().max()==1
    rolepath=OUT/'role_manifest.csv';roles.to_csv(rolepath,index=False)
    inputs=[Path(__file__),BASE/'uq_methods_v1.py',cfgpath,BASE/'UNCERTAINTY_PROTOCOL_V1.md',
            BASE/'cohort/patients.parquet',reservepath,rolepath,BASE/'uncertainty_math_verification_v1.json']
    freeze={'created_utc':datetime.now(timezone.utc).isoformat(),
            'hashes':{str(p.relative_to(BASE)):sha(p) for p in inputs},'development_patients':len(dev),
            'reserved_patients_not_scored':len(reserve),'confirmation_scored':False,
            'calibration_repetitions':cfg['calibration_partitions'],'new_method_claim':False,
            'versions':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__}}
    freezepath=OUT/'protocol_freeze.json'
    if freezepath.exists():
        previous=json.loads(freezepath.read_text(encoding='utf-8'))
        assert previous['hashes']==freeze['hashes'],'Frozen inputs changed; preserve this run and create a new version'
    else:freezepath.write_text(json.dumps(freeze,indent=2),encoding='utf-8')
    quality=quality_audit(ids)
    dev['y0']=np.log1p(dev.ftv_pe_ml_T0);dev['y1']=np.log1p(dev.ftv_pe_ml_T1)
    dev['age']=pd.to_numeric(dev.age_at_screening,errors='coerce')
    dev['early_days']=dev.elapsed_days_from_T0_shifted_dates_T1
    y=np.log1p(dev.ftv_pe_ml_T3.to_numpy());group=dev.site_id_T0.to_numpy()
    predictions=[];intervals=[];settings=[];calibration_records=[]
    for rep in range(cfg['calibration_partitions']):
        for fold in range(cfg['outer_folds']):
            validation=dev.outer_fold.eq(fold).to_numpy()
            calibration=~validation&dev.site_id_T0.isin(calsets[(rep,fold)]).to_numpy()
            proper=~validation&~calibration
            tr=np.flatnonzero(proper);ca=np.flatnonzero(calibration);te=np.flatnonzero(validation)
            xtr=dev.iloc[tr];xcal=dev.iloc[ca];xval=dev.iloc[te]
            assert not set(group[tr])&set(group[ca]) and not set(group[tr])&set(group[te]) and not set(group[ca])&set(group[te])
            ridge,alpha=fit_ridge(xtr,y[tr],group[tr],cfg)
            rcal=np.maximum(0,ridge.predict(xcal));rval=np.maximum(0,ridge.predict(xval))
            # Strict nested center cross-fitting produces training targets for the error scale.
            residual=np.full(len(tr),np.nan)
            for innertrain,innerval in GroupKFold(cfg['inner_folds']).split(xtr,y[tr],group[tr]):
                local,_=fit_ridge(xtr.iloc[innertrain],y[tr][innertrain],group[tr][innertrain],cfg)
                residual[innerval]=np.abs(y[tr][innerval]-np.maximum(0,local.predict(xtr.iloc[innerval])))
            assert np.isfinite(residual).all()
            scalemodel=ridge_pipeline(cfg['scale_alpha']).fit(xtr,np.log(residual+cfg['scale_residual_epsilon']))
            scalecal=np.exp(np.clip(scalemodel.predict(xcal),*cfg['scale_log_bounds']))
            scaleval=np.exp(np.clip(scalemodel.predict(xval),*cfg['scale_log_bounds']))
            prep=preprocessor();ztr=prep.fit_transform(xtr);zcal=prep.transform(xcal);zval=prep.transform(xval)
            bayes=fit_centered_bayes(ztr,y[tr]);bmcal,bscal,_=centered_bayes_predict(bayes,zcal)
            bmval,bsval,bmstd=centered_bayes_predict(bayes,zval)
            bcal=np.maximum(0,bmcal);bval=np.maximum(0,bmval)
            unknown=~xval.arm.isin(xtr.arm.unique()).to_numpy()
            ols=ols_state(ztr,y[tr]);om,osd,omeanstd,estimable=ols_predict(ols,zval,unknown,cfg['row_span_relative_tolerance'])
            opoint=np.maximum(0,om)
            # Full pipeline refits, fixed selected alpha, center resampling only from proper training.
            rng=np.random.default_rng(cfg['seed']+rep*100+fold)
            proper_centers=np.unique(group[tr]);boots=[]
            for _ in range(cfg['bootstrap_model_replicates']):
                centers=rng.choice(proper_centers,size=len(proper_centers),replace=True)
                positions=np.concatenate([np.flatnonzero(group[tr]==site) for site in centers])
                model=ridge_pipeline(alpha).fit(xtr.iloc[positions],y[tr][positions])
                boots.append(np.maximum(0,model.predict(xval)))
            bootsd=np.std(np.asarray(boots),axis=0,ddof=1)
            neighbors=NearestNeighbors(n_neighbors=min(cfg['nearest_neighbors'],len(ztr))).fit(ztr)
            distance=neighbors.kneighbors(zval,return_distance=True)[0].mean(axis=1)
            tie=stable_hashes(xval.canonical_patient_key,'tbme-uq-tie:')
            random_score=stable_hashes(xval.canonical_patient_key,'tbme-uq-random:').astype(float)/np.iinfo(np.uint64).max
            primary_bounds={}
            for coverage in cfg['nominal_coverages']:
                qconstant=calibration_quantile(np.abs(y[ca]-rcal),coverage)
                qadaptive=calibration_quantile(np.abs(y[ca]-rcal)/scalecal,coverage)
                qbayes=calibration_quantile(np.abs(y[ca]-bcal)/bscal,coverage)
                zcrit=norm.ppf((1+coverage)/2);tcrit=t.ppf((1+coverage)/2,ols['dof'])
                methods={
                    'ridge_constant_calibrated':(rval,rval-qconstant,rval+qconstant),
                    'ridge_scaled_calibrated':(rval,rval-qadaptive*scaleval,rval+qadaptive*scaleval),
                    'bayesian_raw':(bval,bmval-zcrit*bsval,bmval+zcrit*bsval),
                    'bayesian_scaled_calibrated':(bval,bval-qbayes*bsval,bval+qbayes*bsval),
                    'ols_student_predictive':(opoint,om-tcrit*osd,om+tcrit*osd),
                }
                calibration_records.append({'repetition':rep,'outer_fold':fold,'coverage':coverage,'n_calibration':len(ca),
                                            'q_constant':qconstant,'q_adaptive':qadaptive,'q_bayesian':qbayes})
                for method,(point,low,high) in methods.items():
                    low=np.maximum(0,low);high=np.maximum(0,high)
                    assert (low<=high).all() and not np.isnan(low).any() and not np.isnan(high).any()
                    if coverage==cfg['primary_coverage']:
                        primary_bounds[method]=(low,high)
                    for j,idx in enumerate(te):
                        intervals.append({'repetition':rep,'outer_fold':fold,'canonical_patient_key':dev.iloc[idx].canonical_patient_key,
                                          'site_id':group[idx],'hr':int(dev.iloc[idx].hr),'her2':int(dev.iloc[idx].her2),
                                          'method':method,'nominal_coverage':coverage,'observed_y3':y[idx],
                                          'point_prediction':point[j],'lower':low[j],'upper':high[j]})
            const=primary_bounds['ridge_constant_calibrated'];adaptive=primary_bounds['ridge_scaled_calibrated']
            for j,idx in enumerate(te):
                predictions.append({'repetition':rep,'outer_fold':fold,'canonical_patient_key':dev.iloc[idx].canonical_patient_key,
                    'site_id_T0':group[idx],'observed_y3':y[idx],'ridge_prediction':rval[j],
                    'ridge_abs_error':abs(y[idx]-rval[j]),'bayesian_prediction':bval[j],'ols_prediction':opoint[j],
                    'unknown_arm':bool(unknown[j]),'ols_estimable':bool(estimable[j]),'bayesian_latent_mean_sd':bmstd[j],
                    'score_learned_scale':scaleval[j],'score_bayesian_sd':bsval[j],'score_ols_scale':osd[j],
                    'score_bootstrap_sd':bootsd[j],'score_feature_distance':distance[j],
                    'score_early_ftv':float(dev.iloc[idx].y1),'score_absolute_early_change':float(abs(dev.iloc[idx].y1-dev.iloc[idx].y0)),
                    'score_random':random_score[j],'tie_hash':int(tie[j]),
                    'constant90_covered':bool(const[0][j]<=y[idx]<=const[1][j]),
                    'adaptive90_covered':bool(adaptive[0][j]<=y[idx]<=adaptive[1][j])})
            settings.append({'repetition':rep,'outer_fold':fold,'n_proper':len(tr),'n_calibration':len(ca),'n_validation':len(te),
                             'proper_centers':len(set(group[tr])),'calibration_centers':','.join(calsets[(rep,fold)]),
                             'ridge_alpha':alpha,'bayesian_noise_sd':float(np.sqrt(1/bayes['model'].alpha_)),
                             'bayesian_covariance_check':bayes['covariance_relative_check'],
                             'ols_rank':ols['rank'],'ols_columns':ols['columns'],'ols_dof':ols['dof'],
                             'unseen_arm_validation':int(unknown.sum()),'nonestimable_ols_validation':int((~estimable).sum())})
            print(json.dumps({'repetition':rep,'fold':fold,'proper':len(tr),'calibration':len(ca),'validation':len(te),'confirmation_scored':False}),flush=True)
            pd.DataFrame(predictions).to_csv(OUT/'development_predictions.csv',index=False)
            pd.DataFrame(settings).to_csv(OUT/'fit_settings.csv',index=False)
    pred=pd.DataFrame(predictions);bands=pd.DataFrame(intervals)
    assert len(pred)==len(dev)*cfg['calibration_partitions'] and not set(pred.canonical_patient_key)&reserve
    assert not pred[[f'score_{x}' for x in SCORES]].isna().any().any()
    pred.to_csv(OUT/'development_predictions.csv',index=False);bands.to_csv(OUT/'prediction_intervals.csv',index=False)
    pd.DataFrame(calibration_records).to_csv(OUT/'calibration_quantiles.csv',index=False)
    metrics=[]
    for keys,g in bands.groupby(['repetition','method','nominal_coverage']):
        metrics.append(dict(zip(['repetition','method','nominal_coverage'],keys))|interval_row_metrics(g))
    pd.DataFrame(metrics).to_csv(OUT/'interval_metrics.csv',index=False)
    center_metrics=[]
    for keys,g in bands[bands.nominal_coverage.eq(cfg['primary_coverage'])].groupby(['repetition','method','site_id']):
        center_metrics.append(dict(zip(['repetition','method','site_id'],keys))|interval_row_metrics(g))
    pd.DataFrame(center_metrics).to_csv(OUT/'center_interval_metrics90.csv',index=False)
    subtype=[]
    for keys,g in bands[bands.nominal_coverage.eq(cfg['primary_coverage'])].groupby(['repetition','method','hr','her2']):
        subtype.append(dict(zip(['repetition','method','hr','her2'],keys))|interval_row_metrics(g))
    pd.DataFrame(subtype).to_csv(OUT/'subtype_interval_metrics90.csv',index=False)
    curves=[];areas=[]
    for rep,g in pred.groupby('repetition'):
        rows=selective_curves(g,cfg['retentions'])
        curves.extend([{'repetition':rep}|r for r in rows])
        for name in SCORES:areas.append({'repetition':rep,'score':name,'aurc':area_from_curve(rows,name)})
        expected=float(g.ridge_abs_error.mean())
        areas.append({'repetition':rep,'score':'expected_random','aurc':expected})
        curves.extend([{'repetition':rep,'score':'expected_random','requested_retention':f,'actual_retained':np.nan,
                        'actual_retention':f,'mae_log1p_ftv':expected,'constant90_selected_coverage':np.nan,
                        'adaptive90_selected_coverage':np.nan} for f in cfg['retentions']])
    pd.DataFrame(curves).to_csv(OUT/'selective_curves.csv',index=False);pd.DataFrame(areas).to_csv(OUT/'selective_areas.csv',index=False)
    primary=pred[pred.repetition.eq(0)].reset_index(drop=True)
    unique_sites=primary.site_id_T0.unique();rng=np.random.default_rng(cfg['seed'])
    needed=sorted(set(x for pair in cfg['primary_contrasts'] for x in pair if x!='expected_random'))
    boot={tuple(pair):[] for pair in cfg['primary_contrasts']}
    for _ in range(cfg['bootstrap_metric_replicates']):
        picked=rng.choice(unique_sites,size=len(unique_sites),replace=True)
        idx=np.concatenate([np.flatnonzero(primary.site_id_T0.to_numpy()==s) for s in picked])
        rows=selective_curves(primary,cfg['retentions'],scores=needed,indices=idx)
        values={name:area_from_curve(rows,name) for name in needed}
        values['expected_random']=float(primary.iloc[idx].ridge_abs_error.mean())
        for pair in boot:boot[pair].append(values[pair[0]]-values[pair[1]])
    primary_areas={r['score']:r['aurc'] for r in areas if r['repetition']==0}
    comparisons=[{'left':pair[0],'right':pair[1],'aurc_difference':primary_areas[pair[0]]-primary_areas[pair[1]],
                  'cluster_bootstrap95_low':float(np.quantile(values,.025)),
                  'cluster_bootstrap95_high':float(np.quantile(values,.975))} for pair,values in boot.items()]
    (OUT/'selective_comparisons.json').write_text(json.dumps(comparisons,indent=2),encoding='utf-8')
    summary={'finished_utc':datetime.now(timezone.utc).isoformat(),'development_patients':len(dev),
             'reserved_patients_not_scored':len(reserve),'confirmation_scored':False,
             'prediction_rows_including_repetitions':len(pred),'interval_rows':len(bands),
             'primary_repetition_common_ridge_mae':float(primary.ridge_abs_error.mean()),
             'primary_unknown_arm_patients':int(primary.unknown_arm.sum()),
             'primary_nonestimable_ols_patients':int((~primary.ols_estimable).sum()),
             'primary_comparisons':comparisons,'measurement_audit':quality}
    (OUT/'execution_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
