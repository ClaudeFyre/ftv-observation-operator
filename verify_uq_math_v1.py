"""Scientific sanity checks before a clinical uncertainty run, not efficacy tests."""
from pathlib import Path
import json
import numpy as np
from uq_methods_v1 import fit_centered_bayes,centered_bayes_predict,calibration_quantile,ols_state,ols_predict


def main():
    rng=np.random.default_rng(27102027);z=rng.normal(size=(90,5));beta=np.array([.3,-.2,.1,.7,-.5])
    y=1.2+z@beta+rng.normal(0,.2,len(z));query=rng.normal(size=(8,5));shift=np.array([20,-100,3,2,9])
    a=fit_centered_bayes(z,y);b=fit_centered_bayes(z+shift,y)
    pa=centered_bayes_predict(a,query);pb=centered_bayes_predict(b,query+shift)
    discrepancies=[float(np.max(np.abs(x-y))) for x,y in zip(pa,pb)]
    assert max(discrepancies)<1e-8
    assert np.all(pa[1]>pa[2]),'Future-observation SD must include noise beyond latent-mean SD'
    assert calibration_quantile([1,2,3,4],.8)==4
    assert np.isinf(calibration_quantile([1,2,3,4],.9))
    # A training design with an absent last feature cannot identify its coefficient.
    train=np.column_stack([z[:,:2],np.zeros(len(z))]);state=ols_state(train,y)
    identifiable=np.array([[.1,.2,0],[.1,.2,1]])
    out=ols_predict(state,identifiable,[False,False],1e-8)
    assert out[3].tolist()==[True,False] and np.isinf(out[1][1])
    result={'clinical_data_used':False,'feature_translation_max_discrepancies':discrepancies,
            'posterior_covariance_precision_check':a['covariance_relative_check'],
            'predictive_noise_term_verified':True,'finite_sample_quantile_boundary_verified':True,
            'rank_deficient_nonestimability_verified':True}
    path=Path(__file__).resolve().parent/'uncertainty_math_verification_v1.json'
    path.write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
