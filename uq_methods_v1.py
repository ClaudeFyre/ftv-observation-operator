"""Established regression/interval tools for a development-only diagnostic study."""
import hashlib
from itertools import combinations
import numpy as np
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import BayesianRidge,Ridge
from sklearn.model_selection import GroupKFold,GridSearchCV
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder,StandardScaler

NUMERIC=['age','hr','her2','y0','y1','early_days']


def preprocessor():
    return ColumnTransformer([
        ('numeric',Pipeline([('impute',SimpleImputer(strategy='median')),('scale',StandardScaler())]),NUMERIC),
        ('arm',OneHotEncoder(handle_unknown='ignore',sparse_output=False),['arm'])])


def ridge_pipeline(alpha=10):
    return Pipeline([('features',preprocessor()),('ridge',Ridge(alpha=alpha))])


def fit_ridge(x,y,groups,cfg):
    search=GridSearchCV(ridge_pipeline(),{'ridge__alpha':cfg['ridge_alphas']},
                        scoring='neg_mean_absolute_error',cv=GroupKFold(cfg['inner_folds']),
                        n_jobs=1,error_score='raise')
    search.fit(x,y,groups=groups)
    return search.best_estimator_,float(search.best_params_['ridge__alpha'])


def calibration_options(outer_training,fold,cfg):
    counts=outer_training.site_id_T0.value_counts()
    centers=sorted(counts.index)
    options=[]
    for size in cfg['calibration_center_sizes']:
        for subset in combinations(centers,size):
            count=sum(counts[c] for c in subset)
            distance=abs(count-cfg['calibration_fraction']*len(outer_training))
            token=f'tbme-uq-cal-v1:{fold}:'+','.join(subset)
            options.append((distance,hashlib.sha256(token.encode()).hexdigest(),subset))
    return [x[2] for x in sorted(options)[:cfg['calibration_partitions']]]


def calibration_quantile(scores,coverage):
    scores=np.asarray(scores,float)
    assert len(scores)>0 and np.isfinite(scores).all() and (scores>=0).all()
    k=int(np.ceil((len(scores)+1)*coverage))
    return float(np.sort(scores)[k-1]) if k<=len(scores) else float('inf')


def fit_centered_bayes(z,y):
    z=np.asarray(z,float);y=np.asarray(y,float)
    zbar=z.mean(axis=0);ybar=y.mean();zc=z-zbar
    model=BayesianRidge(fit_intercept=False,max_iter=500,tol=1e-6).fit(zc,y-ybar)
    # Independent posterior precision solve, including all encoded feature columns.
    precision=model.lambda_*np.eye(z.shape[1])+model.alpha_*(zc.T@zc)
    solved=np.linalg.solve(precision,np.eye(z.shape[1]))
    relative=np.linalg.norm(solved-model.sigma_)/max(np.linalg.norm(solved),1e-15)
    assert relative<1e-6,('posterior covariance discrepancy',relative)
    return {'model':model,'zbar':zbar,'ybar':float(ybar),'n':len(y),'covariance_relative_check':float(relative)}


def centered_bayes_predict(state,z):
    zc=np.asarray(z,float)-state['zbar'];model=state['model'];noise=1/model.alpha_
    rawmean=state['ybar']+zc@model.coef_
    meanvar=np.maximum(0,np.einsum('ij,jk,ik->i',zc,model.sigma_,zc))+noise/state['n']
    predvar=meanvar+noise
    return rawmean,np.sqrt(predvar),np.sqrt(meanvar)


def ols_state(z,y):
    x=np.column_stack([np.ones(len(z)),z]);u,s,vt=np.linalg.svd(x,full_matrices=False)
    rank=int((s>max(x.shape)*np.finfo(float).eps*s[0]).sum())
    basis=vt[:rank];pinv=(basis.T/s[:rank])@u[:,:rank].T
    beta=pinv@y;dof=len(y)-rank
    assert dof>0
    variance=float(np.sum((y-x@beta)**2)/dof)
    covariance=variance*(pinv@pinv.T)
    return {'beta':beta,'dof':dof,'variance':variance,'covariance':covariance,
            'projector':basis.T@basis,'rank':rank,'columns':x.shape[1]}


def ols_predict(state,z,unknown_arm,tolerance):
    x=np.column_stack([np.ones(len(z)),z])
    residual=np.linalg.norm(x-x@state['projector'],axis=1)
    estimable=(residual<=tolerance*np.maximum(1,np.linalg.norm(x,axis=1))) & ~np.asarray(unknown_arm,bool)
    mean=x@state['beta']
    meanvar=np.maximum(0,np.einsum('ij,jk,ik->i',x,state['covariance'],x))
    predictive=np.sqrt(meanvar+state['variance'])
    predictive[~estimable]=np.inf
    meanstd=np.sqrt(meanvar);meanstd[~estimable]=np.inf
    return mean,predictive,meanstd,estimable


def stable_hashes(keys,prefix):
    return np.array([int(hashlib.sha256((prefix+str(x)).encode()).hexdigest()[:16],16) for x in keys],dtype=np.uint64)


SCORES=['learned_scale','bayesian_sd','ols_scale','bootstrap_sd','feature_distance','early_ftv','absolute_early_change','random']


def selective_curves(frame,retentions,scores=SCORES,indices=None):
    data=frame if indices is None else frame.iloc[indices]
    sums={s:np.zeros(len(retentions)) for s in scores};counts=np.zeros(len(retentions))
    constant_covered={s:np.zeros(len(retentions)) for s in scores}
    adaptive_covered={s:np.zeros(len(retentions)) for s in scores}
    for _,group in data.groupby('outer_fold'):
        n=len(group);keep=np.ceil(np.array(retentions)*n).astype(int)
        counts+=keep
        errors=group.ridge_abs_error.to_numpy()
        cc=group.constant90_covered.to_numpy().astype(float);ac=group.adaptive90_covered.to_numpy().astype(float)
        ties=group.tie_hash.to_numpy(dtype=np.uint64)
        for name in scores:
            order=np.lexsort((ties,group['score_'+name].to_numpy()))
            sums[name]+=np.cumsum(errors[order])[keep-1]
            constant_covered[name]+=np.cumsum(cc[order])[keep-1]
            adaptive_covered[name]+=np.cumsum(ac[order])[keep-1]
    rows=[]
    for name in scores:
        risk=sums[name]/counts
        for f,n,e,c,a in zip(retentions,counts,risk,constant_covered[name]/counts,adaptive_covered[name]/counts):
            rows.append({'score':name,'requested_retention':f,'actual_retained':int(n),
                         'actual_retention':float(n/len(data)),'mae_log1p_ftv':float(e),
                         'constant90_selected_coverage':float(c),'adaptive90_selected_coverage':float(a)})
    if 'expected_random' in scores:
        raise ValueError('Expected random is a reference curve, not a patient score')
    return rows


def area_from_curve(rows,name):
    subset=[r for r in rows if r['score']==name]
    x=np.array([r['requested_retention'] for r in subset]);y=np.array([r['mae_log1p_ftv'] for r in subset])
    return float(np.trapezoid(y,x)/(x[-1]-x[0]))
