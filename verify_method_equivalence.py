"""Independent LP/profiling checks for the draft's compatible prediction range."""
from pathlib import Path
import hashlib
import json
import numpy as np
from scipy.optimize import linprog, minimize_scalar, brentq

BASE=Path(__file__).resolve().parent


def main():
    source=BASE/'method_equivalence_config.json'
    cfg=json.loads(source.read_text(encoding='utf-8'))
    digest=hashlib.sha256(source.read_bytes()).hexdigest()
    # Configuration hash recorded before numerical solving.
    (BASE/'method_equivalence_freeze.json').write_text(json.dumps({'config_sha256':digest,'clinical_data_used':False},indent=2),encoding='utf-8')
    a=np.array(cfg['history_design']);y=cfg['observed_log_change'];sd=cfg['gaussian_sd_log_change']
    bounds=cfg['parameter_bounds'];tol=cfg['scaled_loss_tolerance']
    band=sd*np.sqrt(tol)
    result={'config_sha256':digest,'clinical_data_used':False,'examples':{}}
    for label,design in cfg['future_designs'].items():
        d=np.array(design)
        lowsolve=linprog(d,A_ub=np.array([a,-a]),b_ub=np.array([y+band,-y+band]),bounds=bounds,method='highs')
        highsolve=linprog(-d,A_ub=np.array([a,-a]),b_ub=np.array([y+band,-y+band]),bounds=bounds,method='highs')
        assert lowsolve.success and highsolve.success
        lp=[float(lowsolve.fun),float(-highsolve.fun)]
        # Independent profile: fix z and minimize its historical discrepancy over k.
        def profile(z):
            # r=(z-d[1]*k)/d[0] and r/k must remain in the domain.
            lo=max(bounds[1][0],(z-d[0]*bounds[0][0])/d[1])
            hi=min(bounds[1][1],(z-d[0]*bounds[0][1])/d[1])
            if lo>hi: return float('inf')
            def loss(k):
                r=(z-d[1]*k)/d[0]
                return ((a[0]*r+a[1]*k-y)/sd)**2
            if hi-lo<1e-14: return loss(lo)
            opt=minimize_scalar(loss,bounds=(lo,hi),method='bounded',options={'xatol':1e-14})
            return min(loss(lo),loss(hi),float(opt.fun))
        corners=[d[0]*r+d[1]*k for r in bounds[0] for k in bounds[1]]
        domain=[min(corners),max(corners)]
        mid=float(d@np.array([0.01,0.03]))
        def root(z): return profile(z)-tol
        p_lo=domain[0] if root(domain[0])<=0 else brentq(root,domain[0],mid,xtol=1e-12)
        p_hi=domain[1] if root(domain[1])<=0 else brentq(root,mid,domain[1],xtol=1e-12)
        err=max(abs(lp[0]-p_lo),abs(lp[1]-p_hi))
        assert err<cfg['endpoint_tolerance'],(label,lp,p_lo,p_hi,err)
        result['examples'][label]={'direct_feasible_LP':lp,'profiled_loss_interval':[p_lo,p_hi],
                                  'maximum_endpoint_difference':err}
    (BASE/'method_equivalence_result.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__=='__main__': main()
