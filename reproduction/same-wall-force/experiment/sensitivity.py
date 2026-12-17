"""Conditional shape tests, using shared individual-gap and common-offset errors."""
from apparatus import Fit, HERE, np, PchipInterpolator, minimize_scalar, brentq
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import norm
import json

def tangent_test(fit, case, L_um):
    # Testing a specified L, take a directional contrast towards Newton. Removing the
    # three model columns by projection makes the mean of the contrast zero at that L
    # for *any* three torque amplitudes. The direction towards Newton is chosen with
    # unit nominal geometric amplitudes independent of the observed torques.
    table=fit.total(L_um/1000,case)
    fn=PchipInterpolator(fit.ds,table,axis=1)
    nfn=PchipInterpolator(fit.ds,fit.newt,axis=1)
    t=fn(fit.gap).T; n=nfn(fit.gap).T; dt=fn.derivative()(fit.gap).T
    cases={}
    for cal in [1.,1.15]:
        # Nominal common amplitude for propagating gap errors only. 1.15 is a
        # stress test, not an official prior. Harmonic amplitudes in the mean are free.
        nr=len(fit.gap)
        cov=np.diag(fit.err.T.ravel()**2)
        for j in range(nr):
            v=dt[j]*cal*fit.sd[j]
            cov[j*3:j*3+3,j*3:j*3+3]+=np.outer(v,v)
        common=dt.ravel()*cal*.0014
        cov+=np.outer(common,common)
        chol=cholesky(cov,lower=True)
        def whiten(a): return solve_triangular(chol,a,lower=True)
        model=whiten((t[:,:,None]*np.eye(3)[None,:,:]).reshape(-1,3))
        newton=whiten(n.ravel())
        direction=newton-model@np.linalg.lstsq(model,newton,rcond=None)[0]
        direction/=np.linalg.norm(direction)
        score=float(direction@whiten(fit.data.T.ravel()))
        cases[cal]={'z_toward_Newton':score,'one_sided_p':float(norm.sf(score)),
                    'normalized_mean_projection_error':float(np.max(np.abs(direction@model)) / np.linalg.norm(model))}
    return cases

def edges(fit,use):
    out={}
    for case in ('soft','stiff'):
        fn=lambda L:fit.chisq(fit.total(L,case),use=use)
        best=minimize_scalar(fn,bounds=(.0005,.012),method='bounded')
        f=lambda L:fn(L)-best.fun-3.84
        hi=.012
        while f(hi)<0 and hi<.12: hi*=1.5
        out[case]=brentq(f,best.x,hi)*1000 if f(hi)>0 else None
    return out

def main():
    result={'reduced_profile_first_crossing_um':{},'pointwise_conditional_contrast':{}}
    for label,offset,minimum,u in [('as_tabulated',0,0,(0,1,2)),('gap_plus_4_um',4,0,(0,1,2)),
                                   ('omit_noisy_gaps_under_52_um',0,52,(0,1,2)),
                                   ('120_only',0,0,(0,)),('18_and_54_only',0,0,(1,2))]:
        f=Fit('fine');sel=f.gap*1000>=minimum
        f.gap=f.gap[sel]+offset/1000;f.sd=f.sd[sel]; f.data=f.data[:,sel];f.err=f.err[:,sel]
        result['reduced_profile_first_crossing_um'][label]=edges(f,u)
    f=Fit('fine')
    for case in ('soft','stiff'):
        result['pointwise_conditional_contrast'][case]={L:tangent_test(f,case,L) for L in [3,4,5,6,7,10]}
    (HERE/'sensitivity.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result['reduced_profile_first_crossing_um'],indent=2))
    for case,items in result['pointwise_conditional_contrast'].items():
        print(case,[(k,round(v[1.15]['z_toward_Newton'],2)) for k,v in items.items()])
if __name__=='__main__':main()
