"""Exploratory development-only evaluation; no fitting or reserved-center scoring."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
import numpy as np
import pandas as pd
from uq_methods_v1 import selective_curves,area_from_curve

B=Path(__file__).resolve().parent
R=B.parents[1]
O=B/'measurement_robustness_v3'
SCORES=['learned_scale','early_ftv','bootstrap_sd','bayesian_sd','linear_quantile_width']
RET=np.round(np.arange(.5,1.001,.05),2).tolist()


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def summarize(g):
    return dict(n=len(g),coverage=float(g.covered.mean()),mean_width=float(g.width.mean()),
        mean_interval_score=float(g.interval_score.mean()),point_mae=float(g.abs_error.mean()))


def groups_metrics(frame,columns):
    rows=[]
    for keys,g in frame.groupby(columns,observed=True):
        keys=keys if isinstance(keys,tuple) else (keys,)
        rows.append(dict(zip(columns,keys))|summarize(g))
    return pd.DataFrame(rows)


def reviewed_cases():
    """Read locally held review case IDs; individual identifiers are not distributed."""
    p=B/'clinical_review_cases.txt'
    if not p.exists():
        return set()
    return {ln.strip() for ln in p.read_text(encoding='utf-8').splitlines()
            if ln.strip() and not ln.startswith('#')}


def populations(dev):
    reviewed=reviewed_cases()
    pops={'all_development':set(dev.index),'T1_gt_0p1mL':set(dev[dev.ftv_pe_ml_T1>.1].index),
        'T1_gt_1mL':set(dev[dev.ftv_pe_ml_T1>1].index),
        'T3_positive_retrospective':set(dev[dev.ftv_pe_ml_T3>0].index),
        'T3_gt_1mL_retrospective':set(dev[dev.ftv_pe_ml_T3>1].index)}
    if reviewed:
        pops['without_reviewed_cases_in_evaluation']=set(dev.index)-reviewed
    return pops


def main():
    O.mkdir(exist_ok=True)
    upstream={}
    for folder in ['uncertainty_v1','quantile_v2']:
        f=json.loads((B/folder/'protocol_freeze.json').read_text(encoding='utf-8'))
        assert all(sha(B/p)==h for p,h in f['hashes'].items()),folder
        upstream[folder]=True
    partition=pd.read_csv(B/'baseline_results/partition_manifest.csv')
    ids=set(partition[partition.role.eq('development')].canonical_patient_key)
    reserved=set(partition[partition.role.eq('confirmation_reserved_not_scored')].canonical_patient_key)
    assert len(ids)==544 and len(reserved)==148 and not ids&reserved
    cols=['canonical_patient_key','site_id_T0','ftv_pe_ml_T0','ftv_pe_ml_T1','ftv_pe_ml_T3']
    dev=pd.read_parquet(B/'cohort/patients.parquet',columns=cols,
        filters=[('canonical_patient_key','in',sorted(ids))]).set_index('canonical_patient_key').sort_index()
    assert set(dev.index)==ids and dev.site_id_T0.nunique()==16
    v1=pd.read_csv(B/'uncertainty_v1/prediction_intervals.csv')
    v1=v1[np.isclose(v1.nominal_coverage,.9)].copy()
    v2=pd.read_csv(B/'quantile_v2/prediction_intervals90.csv')
    bands=pd.concat([v1,v2],ignore_index=True)
    assert not set(bands.canonical_patient_key)&reserved
    assert bands.groupby(['repetition','method']).canonical_patient_key.nunique().eq(544).all()
    assert not bands.duplicated(['repetition','method','canonical_patient_key']).any()
    bands=bands.merge(dev[['ftv_pe_ml_T1','ftv_pe_ml_T3']],left_on='canonical_patient_key',right_index=True,validate='many_to_one')
    assert np.allclose(bands.observed_y3,np.log1p(bands.ftv_pe_ml_T3),atol=1e-12)
    pred=pd.read_csv(B/'quantile_v2/development_predictions.csv',dtype={'tie_hash':'uint64'})
    assert not set(pred.canonical_patient_key)&reserved and pred.groupby('repetition').size().eq(544).all()
    inputs=[Path(__file__),B/'MEASUREMENT_ROBUSTNESS_V3_2026-10-29.md',B/'cohort/patients.parquet',
        B/'baseline_results/partition_manifest.csv',B/'uncertainty_v1/protocol_freeze.json',
        B/'uncertainty_v1/prediction_intervals.csv',B/'quantile_v2/protocol_freeze.json',
        B/'quantile_v2/prediction_intervals90.csv',B/'quantile_v2/development_predictions.csv',
        R/'papers/tbme_digital_twin/新建文件夹/specialist_review_complete_2026-10-28/specialist_review_form_prereview_2026-10-29_v2.xlsx']
    freeze=dict(execution_date='2026-10-29',recorded_utc=datetime.now(timezone.utc).isoformat(),
        hashes={str(p.relative_to(R)):sha(p) for p in inputs},post_result_development_extension=True,
        upstream_frozen_hashes_verified=upstream,confirmation_scored=False,models_refitted=False)
    fp=O/'protocol_freeze.json'
    if fp.exists():assert json.loads(fp.read_text(encoding='utf-8'))['hashes']==freeze['hashes']
    else:fp.write_text(json.dumps(freeze,indent=2),encoding='utf-8')
    bands['covered']=(bands.lower<=bands.observed_y3)&(bands.observed_y3<=bands.upper)
    bands['width']=bands.upper-bands.lower
    bands['interval_score']=bands.width+20*np.maximum(bands.lower-bands.observed_y3,0)+20*np.maximum(bands.observed_y3-bands.upper,0)
    bands['abs_error']=abs(bands.point_prediction-bands.observed_y3)
    assert np.isfinite(bands[['width','interval_score','abs_error']]).all().all()
    labels=['T1_zero','T1_(0,0.1]','T1_(0.1,1]','T1_(1,10]','T1_gt10']
    values=bands.ftv_pe_ml_T1.to_numpy()
    bands['landmark_bin']=pd.Categorical(np.select([values==0,values<=.1,values<=1,values<=10],labels[:4],default=labels[4]),categories=labels,ordered=True)
    bands['endpoint_group']=np.where(bands.ftv_pe_ml_T3.eq(0),'T3_zero','T3_positive')
    bands.to_csv(O/'development_evaluation_rows90.csv',index=False)
    full=groups_metrics(bands,['repetition','method']);full.to_csv(O/'full_interval_metrics90.csv',index=False)
    centers=groups_metrics(bands,['repetition','method','site_id']);centers.to_csv(O/'center_metrics90.csv',index=False)
    groups_metrics(bands,['repetition','method','landmark_bin']).to_csv(O/'landmark_bin_metrics90.csv',index=False)
    groups_metrics(bands,['repetition','method','endpoint_group']).to_csv(O/'endpoint_zero_metrics90.csv',index=False)
    center_summary=[]
    for (rep,method),g in centers.groupby(['repetition','method']):
        g20=g[g.n>=20]
        center_summary.append(dict(repetition=int(rep),method=method,centers=len(g),center_n_min=int(g.n.min()),
            center_n_max=int(g.n.max()),macro_coverage=float(g.coverage.mean()),
            macro_interval_score=float(g.mean_interval_score.mean()),macro_mae=float(g.point_mae.mean()),
            min_center_coverage=float(g.coverage.min()),max_center_coverage=float(g.coverage.max()),
            centers_coverage_below80=int((g.coverage<.8).sum()),centers_n_ge20=len(g20),
            min_coverage_n_ge20=float(g20.coverage.min()),max_coverage_n_ge20=float(g20.coverage.max())))
    pd.DataFrame(center_summary).to_csv(O/'center_summary90.csv',index=False)
    pops=populations(dev);metrics=[];curves=[];areas=[]
    for name,pop in pops.items():
        assert pop<=ids and not pop&reserved
        frame=bands[bands.canonical_patient_key.isin(pop)]
        m=groups_metrics(frame,['repetition','method']);m.insert(0,'population',name);metrics.append(m)
        for rep,g in pred[pred.canonical_patient_key.isin(pop)].groupby('repetition'):
            cc=selective_curves(g,RET,scores=SCORES)
            curves.extend([dict(population=name,repetition=rep)|r for r in cc])
            areas.extend([dict(population=name,repetition=rep,score=s,n=len(g),aurc=area_from_curve(cc,s)) for s in SCORES])
    pd.concat(metrics,ignore_index=True).to_csv(O/'sensitivity_interval_metrics90.csv',index=False)
    pd.DataFrame(curves).to_csv(O/'sensitivity_selective_curves.csv',index=False)
    pd.DataFrame(areas).to_csv(O/'sensitivity_selective_areas.csv',index=False)
    pd.DataFrame([dict(population=name,n=len(pop),removed=544-len(pop)) for name,pop in pops.items()]).to_csv(O/'sensitivity_population_counts.csv',index=False)
    # Paired patient-weighted differences, resampling complete source centers.
    primary=bands[bands.repetition.eq(0)]
    boot=[];rng=np.random.default_rng(20261029)
    for comparator in ['bayesian_raw','linear_quantile_raw']:
        a=primary[primary.method.eq('linear_quantile_cqr')].set_index('canonical_patient_key').sort_index()
        z=primary[primary.method.eq(comparator)].set_index('canonical_patient_key').loc[a.index]
        assert np.array_equal(a.site_id,z.site_id)
        for metric in ['interval_score','covered']:
            delta=a[metric].astype(float)-z[metric].astype(float)
            grouped=pd.DataFrame({'delta':delta,'site':a.site_id}).groupby('site').delta.agg(['sum','size'])
            draws=rng.integers(0,len(grouped),size=(2000,len(grouped)))
            values=grouped['sum'].to_numpy()[draws].sum(axis=1)/grouped['size'].to_numpy()[draws].sum(axis=1)
            lo,hi=np.quantile(values,[.025,.975])
            boot.append(dict(method='linear_quantile_cqr',comparator=comparator,metric=metric,
                difference=float(delta.mean()),lower95=float(lo),upper95=float(hi),centers=len(grouped),
                bootstrap_resamples=2000,interpretation='descriptive paired center bootstrap conditional on fitted models'))
    pd.DataFrame(boot).to_csv(O/'paired_center_bootstrap_contrasts.csv',index=False)
    summary=dict(execution_date='2026-10-29',unique_development_patients=544,development_centers=16,
        calibration_repetitions=3,repetitions_are_not_independent_cohorts=True,reserved_patients_not_scored=148,
        post_result_extension=True,models_refitted=False,confirmation_scored=False,
        primary_full_metrics=full[full.repetition.eq(0)].to_dict('records'),
        primary_center_summary=[r for r in center_summary if r['repetition']==0],
        population_counts=[dict(population=k,n=len(v)) for k,v in pops.items()],paired_contrasts=boot)
    (O/'execution_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
