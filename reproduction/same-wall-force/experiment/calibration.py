"""Exploratory calibrated-ratio check. Apparatus inputs and assumptions in README.md."""
from published_figure_check import Fit, FigureFit, HERE, np, PchipInterpolator, minimize_scalar, brentq
import csv,json
class Calibrator:
    def __init__(self,angle=0.,radii=(3.175,31.75),offset=6.78,ngrid=192):
        self.radii=radii
        # mm, kg. Actual 2020 radii of the *placement circles*, masses and offsets.
        r,R,z=16.48,190.5,3.65
        phase=np.arange(ngrid)*2*np.pi/ngrid
        arms=np.arange(3)*2*np.pi/3; outer=phase[:,None,None]+arms[None,:,None]
        inner=arms[None,None,:]
        x,y=r*np.cos(inner),r*np.sin(inner)
        X,Y=R*np.cos(outer)+offset*np.cos(angle),R*np.sin(outer)+offset*np.sin(angle)
        self.dist=np.sqrt((X-x)**2+(Y-y)**2+z*z)
        self.torque=(x*Y-y*X)/self.dist**3
        self.f3=2*np.exp(-3j*phase)/ngrid
        self.ref=complex(self.f3@np.sum(self.torque,axis=(1,2)))
        self.newton_fNm=abs(self.ref)*6.6742e-11*4.8159e-4*1.1366*1e18
        self.grid=np.geomspace(.1,1e5,500)
        vals=np.array([self.response(lam) for lam in self.grid])
        with np.errstate(over="ignore"):  # subnormal exponential tails underflow harmlessly
            self.re=PchipInterpolator(np.log(self.grid),vals.real)
            self.im=PchipInterpolator(np.log(self.grid),vals.imag)
    @staticmethod
    def scaled_sphere(x):
        if x<.08: return np.exp(-x)*(1+x*x/10+x**4/280+x**6/15120)
        return 1.5*((x-1)+(x+1)*np.exp(-2*x))/x**3
    def response(self,lam):
        a,b=self.radii
        q=(self.dist-a-b)/lam
        fac=self.scaled_sphere(a/lam)*self.scaled_sphere(b/lam)
        radial=(1+self.dist/lam)*np.exp(-q)*fac
        return (self.f3@np.sum(self.torque*radial,axis=(1,2)))/self.ref
    def calibration(self,modes,L):
        lam,w=np.array(modes).T
        lam*=L
        ok=lam>=self.grid[0]
        v=np.log(np.clip(lam[ok],self.grid[0],self.grid[-1]))
        return abs(1+np.sum(w[ok]*(self.re(v)+1j*self.im(v))))
class CalibratedFigure(FigureFit):
    def chi_ratio(self,case,L,cal):
        table=self.base.total(L,case)
        ratio=cal.calibration(self.base.modes[case],L)
        tf=PchipInterpolator(self.base.ds,table,axis=1)
        def eval_gap(off):
            ys=[];ts=[];es=[]
            for i,(s,y,e,N) in enumerate(self.obs):
                s=s/1000
                ys.extend(y);es.extend(e)
                ts.extend(N*tf(s+off)[i]/(self.nf(s)[i]*ratio))
            y=np.array(ys);t=np.array(ts);e=np.array(es)
            # Independent laboratory calibration uncertainty. Published Newton curve is
            # already conditional on the collaboration's baseline fit. This is a sensitivity study.
            p=.005
            a=(np.sum(t*y/e**2)+1/p**2)/(np.sum(t*t/e**2)+1/p**2)
            return np.sum(((y-a*t)/e)**2)+((a-1)/p)**2+(off/.0014)**2
        v=minimize_scalar(eval_gap,bounds=(-.007,.007),method='bounded',options={'xatol':1e-9})
        return float(v.fun),float(ratio)
def main():
    f=CalibratedFigure(Fit('fine')); c=Calibrator()
    sol={'newton_calibrator_fNm':c.newton_fNm,'physics':{},'parameter_checks':{}}
    rows=[]
    for case in ('soft','stiff'):
        fn=lambda L:f.chi_ratio(case,L,c)[0]
        best=minimize_scalar(fn,bounds=(.001,.007),method='bounded',options={'xatol':1e-10})
        ls=np.unique(np.r_[np.geomspace(.001,10000,200),np.array([.004,.005,.006,.01,.1,1,10,100,1000])])
        vv=[]
        for L in ls:
            v,cval=f.chi_ratio(case,L,c); vv.append(v-best.fun)
            rows.append((case,L*1000,cval,v,v-best.fun))
        roots=[brentq(lambda L:fn(L)-best.fun-3.84,ls[i],ls[i+1])*1000 for i in range(len(ls)-1) if (vv[i]-3.84)*(vv[i+1]-3.84)<0]
        sol['physics'][case]={'best_L_um':1000*best.x,'crossings_um':roots,'delta_chi2_at_L_6um':fn(.006)-best.fun}
    for tag,cal in [('finite_spheres_offset_rotated',Calibrator(angle=np.pi/6)),
                    ('point_spheres_centered',Calibrator(radii=(0.,0.),offset=0.)),
                    ('sphere_radii_plus_10pct',Calibrator(radii=(3.4925,34.925))),
                    ('double_angular_resolution',Calibrator(ngrid=384))]:
        chk={'newton_calibrator_fNm':cal.newton_fNm}
        for case in ('soft','stiff'):
            fun=lambda L:f.chi_ratio(case,L,cal)[0]
            minval=minimize_scalar(fun,bounds=(.001,.008),method='bounded').fun
            roots=sol['physics'][case]['crossings_um']
            chk[case]=[brentq(lambda L:fun(L)-minval-3.84,r/1000*.7,r/1000*1.3)*1000 for r in roots]
        sol['parameter_checks'][tag]=chk
    with (HERE/'calibrated_scan.csv').open('w') as fp:
        w=csv.writer(fp);w.writerow(['case','L_um','sphere_calibration_ratio','chi2','delta_chi2']);w.writerows(rows)
    (HERE/'calibrated_summary.json').write_text(json.dumps(sol,indent=2)+'\n')
    print(json.dumps(sol,indent=2))
if __name__=='__main__':main()
