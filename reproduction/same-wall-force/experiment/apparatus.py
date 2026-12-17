"""Reduced fit to Lee (2020) Appendix A.1. Length in mm, torques in fNm.
Run extract, geometry, then fit, using one numerical thread.
"""
import os
for key in ["OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"]:
    os.environ[key]="1"
import argparse, csv, json, re
from pathlib import Path
import numpy as np
from scipy.special import jv
from scipy.optimize import minimize_scalar, brentq
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss

HERE=Path(__file__).resolve().parent
HARM=(120,18,54)
# UW dissertation Tables 4.2–4.5, 11.3. Foils 2 and 4, radii in mm,
# full subtended angles in deg, thicknesses in mm, total removed masses in grams.
FOILS={
120: [(13.0032,22.9971,1.4915,.05433,.65749),(13.0046,22.9980,1.4895,.09858,1.19856)],
18: [(23.5052,25.9983,9.9809,.05413,.22402),(23.5062,25.9997,9.9837,.09862,.40955)]}

def extract(path):
    s=Path(path).read_text().split("The following is the list of data runs used in the final torque fit")[-1].split("A.2   Gravitational Centering Data")[0]
    rows=[]
    for line in s.splitlines():
        m=re.match(r"\s*([kr]un\d{4}[a-z]?)\s+(.*)",line)
        if m and m[2].count("±")==4:
            v=[float(x) for x in m[2].replace("±"," ").split()]
            rows.append((m[1],*v))
    assert len(rows)==95 and len(set(x[0] for x in rows))==95, len(rows)
    with (HERE/"lee_A1_torques.csv").open("w") as f:
        w=csv.writer(f); w.writerow(["run","gap_um","sd_gap_um","t120","sd120","t18","sd18","t54","sd54"]); w.writerows(rows)

def geometry(tag):
    fine=tag=="fine"
    dk,kmax=(.01875,120) if fine else (.025,90)
    k=np.arange(dk/2,kmax,dk)
    nodes,w=leggauss(8)
    result={}
    for m in HARM:
        n=120 if m==120 else 18
        f=np.ones_like(k)*8*m*6.6743e-11/(m/n)**2
        for i,(lo,hi,angle,t,mass) in enumerate(FOILS[n]):
            rad=np.deg2rad(angle)
            rho=mass*1e6/(n*rad*(hi**2-lo**2)*t/2)-1162
            parts=int(np.ceil((hi-lo)*kmax/(11 if fine else 13)))
            edges=np.linspace(lo,hi,parts+1)
            d=(edges[1]-edges[0])/2
            r=(edges[:-1,None]+d*(1+nodes)).ravel()
            weights=(d*r*np.tile(w,parts))
            radial=np.concatenate([jv(m,a[:,None]*r)@weights for a in np.array_split(k,50)])
            f*=rho*np.sin(m*rad/2)*radial
        result[str(m)]=f*k*dk
    np.savez(HERE/("bessel_"+tag+".npz"),k=k,**result)

def make_tables(tag):
    # Positive ranges logarithmically spaced. Very short ranges make negligible torque.
    geom=np.load(HERE/("bessel_"+tag+".npz"))
    k=geom["k"]
    ds=np.r_[np.linspace(.038,.39,89),np.geomspace(.395,3.5,100)]
    ranges=np.geomspace(.001,1000,390 if tag=="fine" else 270)
    alltab=[]
    for m in HARM:
        n=120 if m==120 else 18
        ts=[row[3] for row in FOILS[n]]
        tab=[]
        for lam in [np.inf,*ranges]:
            q=np.hypot(k,1/lam)
            shape=geom[str(m)]*(-np.expm1(-ts[0]*q))*(-np.expm1(-ts[1]*q))/q**3
            tab.append(np.exp(-ds[:,None]*q)@shape)
        alltab.append(tab)
    np.savez(HERE/("templates_"+tag+".npz"),ranges=ranges,ds=ds,torque=alltab)

class Fit:
    def __init__(self,tag):
        data=np.loadtxt(HERE/"lee_A1_torques.csv",skiprows=1,delimiter=",",usecols=range(1,9))
        self.gap,self.sd=data[:,:2].T/1000
        self.data,self.err=data[:,2::2].T,data[:,3::2].T
        basis=np.load(HERE/("templates_"+tag+".npz"))
        self.ds=basis["ds"]; self.r=basis["ranges"]
        self.newt=basis["torque"][:,0]
        with np.errstate(over="ignore"):  # harmonic means involving physically negligible subnormal tails
            self.f=PchipInterpolator(np.log(self.r),basis["torque"][:,1:],axis=1)
        self.modes={}
        with (HERE.parent/"modes.csv").open() as f:
            for row in csv.DictReader(f):
                self.modes.setdefault(row["wall_case"],[]).append((float(row["yukawa_range_over_L"]),float(row["amplitude"])))
    def term(self,lam):
        if lam<self.r[0]: return np.zeros_like(self.newt)
        if lam>self.r[-1]: return self.newt
        return self.f(np.log(lam))
    def total(self,L,case):
        total=self.newt.copy()
        for r,a in self.modes[case]:
            if r*L>=self.r[0]:
                total += a*self.term(r*L)
        return total
    def chisq(self,total,use=(0,1,2),return_params=False):
        # Profile independently floating multiplicative normalizations by harmonic.
        # Use published per-run sd and slope-dependent gap error; common offset with metrology prior.
        u=list(use); gap=self.gap; sd=self.sd
        y,err=self.data[u],self.err[u]
        interp=PchipInterpolator(self.ds,total[u],axis=1)
        deriv=interp.derivative()
        def profile(off):
            t=interp(gap+off); d=deriv(gap+off)
            a=np.ones((len(u),1))
            for _ in range(4):
                wt=1/(err**2+(sd*d*a)**2)
                a=(np.sum(wt*t*y,axis=1)/np.sum(wt*t*t,axis=1))[:,None]
            h=(sd*d)**2
            for _ in range(5):
                res=y-a*t
                v=err**2+a*a*h
                slope=np.sum(-t*res/v-a*h*res**2/v**2,axis=1)
                curvature=np.sum(t*t/v+4*a*t*h*res/v**2-h*res**2/v**2+4*a*a*h*h*res**2/v**3,axis=1)
                step=(slope/curvature)[:,None]
                a-=step
                if np.max(np.abs(step))<1e-12:
                    break
            chi=np.sum((y-a*t)**2/(err**2+a*a*h))+(off/.0014)**2
            return float(chi),a[:,0]
        res=minimize_scalar(lambda off:profile(off)[0],bounds=(-.006,.006),method="bounded",options={"xatol":1e-9})
        c,a=profile(res.x)
        return (c,a.tolist(),res.x) if return_params else c
    def scan(self,tag):
        c0,amps,off=self.chisq(self.newt,return_params=True)
        result={"newton_chi2":c0,"newton_amplitude_factors":amps,"newton_gap_shift_um":off*1000,"single_yukawa":{},"model":{}}
        for lam in [.025,.035,.04,.05,.063,.1]:
            yuk=self.term(lam)
            fun=lambda a:self.chisq(self.newt+a*yuk)
            best=minimize_scalar(fun,method="bounded",bounds=(-10,15)).x
            err=brentq(lambda a:fun(a)-fun(best)-1,best,best+100)-best
            result["single_yukawa"][lam]={"alpha_hat":best,"sigma_plus":err,"chi_min":fun(best)}
        ls=np.unique(np.r_[np.geomspace(.001,1000,191),np.linspace(.002,.012,51)])
        rows=[]
        for case in ["soft","stiff"]:
            vals=[self.chisq(self.total(L,case)) for L in ls]
            bestidx=np.argmin(vals)
            best=minimize_scalar(lambda L:self.chisq(self.total(L,case)),bounds=(ls[max(0,bestidx-1)],ls[min(bestidx+1,len(ls)-1)]),method="bounded",options={"xatol":1e-10})
            def delta(L): return self.chisq(self.total(L,case))-best.fun
            crosses={}
            for level in [3.84,6.17,9,25]:
                roots=[brentq(lambda L:delta(L)-level,ls[i],ls[i+1]) for i in range(len(ls)-1) if (vals[i]-best.fun-level)*(vals[i+1]-best.fun-level)<0]
                crosses[level]=[1000*r for r in roots]
            result["model"][case]={"best_L_um":best.x*1000,"best_chi2":best.fun,"delta_chi2_crossings_um":crosses}
            rows.extend((case,L*1000,v,v-best.fun) for L,v in zip(ls,vals))
        with (HERE/("fit_scan_"+tag+".csv")).open("w") as f:
            w=csv.writer(f); w.writerow(["case","L_um","chi2","delta_chi2"]); w.writerows(rows)
        (HERE/("fit_"+tag+".json")).write_text(json.dumps(result,indent=2)+"\n")
        print(json.dumps(result,indent=2),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("operation",choices=["extract","geometry","fit"]);p.add_argument("arg");a=p.parse_args()
    if a.operation=="extract": extract(a.arg)
    elif a.operation=="geometry": geometry(a.arg);make_tables(a.arg)
    else: Fit(a.arg).scan(a.arg)
