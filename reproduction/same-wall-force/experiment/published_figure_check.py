"""Independent binned cross-check from Lee et al., arXiv:2002.11761, fig5a.pdf.
Use pdftocairo -svg fig5a.pdf fig5a.svg. Then run this file with that SVG.
"""
import csv, json, re, sys
from xml.etree import ElementTree
from apparatus import HERE, HARM, Fit, PchipInterpolator, np, minimize_scalar, brentq

def extract(svg):
    root=ElementTree.parse(svg)
    # Native PDF vector coordinates before the common page transformation. Major ticks:
    # 10^-4 and 10^-3 m; 0 and 2 fNm. Assert that the corresponding lines are present.
    major_x=(1376.796875,3333.242188); major_y=(629.84375,2907.460938)
    colors=('rgb(0%, 0%, 100%)','rgb(0%, 50%, 0%)','rgb(100%, 0%, 0%)')
    lines=[{}, {}, {}]; errors=[{}, {}, {}]; black=[]
    for e in root.iter():
        col=e.get('stroke'); d=e.get('d','')
        if col not in colors+('rgb(0%, 0%, 0%)',) or 'C' in d or 'Z' in d or not d: continue
        xy=np.array([float(x) for x in re.findall(r'-?[\d.]+',d)]).reshape(-1,2)
        if col=='rgb(0%, 0%, 0%)':
            if len(xy)==2: black.extend(xy)
            continue
        i=colors.index(col)
        if len(xy)>20: lines[i].update(dict(xy))
        if len(xy)==2 and xy[0,0]==xy[1,0]: errors[i][xy[0,0]]=sorted(xy[:,1])
    black=np.array(black)
    assert all(np.any(black[:,0]==v) for v in major_x) and all(np.any(black[:,1]==v) for v in major_y)
    scale=(major_y[1]-major_y[0])/2
    rows=[]
    for x in sorted(lines[1]):
        s=100*10**((x-major_x[0])/(major_x[1]-major_x[0]))
        for i in range(3):
            lo,hi=errors[i][x]
            pred=lines[i].get(x)
            # One almost-zero Newton ordinate is absent in the 120 harmonic at 2.55 mm.
            # Omit that measurement from the binned cross-check, keeping all 285 in the main fit.
            if pred is not None:
                rows.append((HARM[i],s,(.5*(hi+lo)-major_y[0])/scale,(hi-lo)/2/scale,(pred-major_y[0])/scale))
    assert len(rows)==122 and min(x[3] for x in rows)>0
    with (HERE/'lee_fig5_bins.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['harmonic','gap_um','torque_fNm','error_fNm','published_Newton_fNm']);w.writerows(rows)

class FigureFit:
    def __init__(self,base):
        self.base=base
        rows=np.loadtxt(HERE/'lee_fig5_bins.csv',skiprows=1,delimiter=',')
        self.obs=[rows[rows[:,0]==h].T[1:] for h in HARM]
        self.nf=PchipInterpolator(base.ds,base.newt,axis=1)
    def chi(self,table,free=True):
        tf=PchipInterpolator(self.base.ds,table,axis=1)
        def eval_gap(off):
            chi=(off/.0014)**2
            for i,(s,y,e,N) in enumerate(self.obs):
                s=s/1000
                # Use the published binned Newton curve for each run group. Apply the computed
                # ratio of modified torques to same-gap ideal Newton (plus common offset).
                t=N*tf(s+off)[i]/self.nf(s)[i]
                scale=np.sum(t*y/e**2)/np.sum(t**2/e**2) if free else 1
                chi+=np.sum(((y-scale*t)/e)**2)
            return chi
        return minimize_scalar(eval_gap,bounds=(-.007,.007),method='bounded',options={'xatol':1e-9}).fun
    def run(self):
        result={}
        for free in [True,False]:
            out={'newton_chi2':self.chi(self.base.newt,free),'single_Yukawa':{},'model':{}}
            for lam in [.025,.035,.04,.05,.063,.1]:
                y=self.base.term(lam)
                fn=lambda a:self.chi(self.base.newt+a*y,free)
                best=minimize_scalar(fn,method='bounded',bounds=(-10,15))
                out['single_Yukawa'][lam]=[best.x,brentq(lambda a:fn(a)-best.fun-1,best.x,best.x+60)-best.x]
            for case in ['soft','stiff']:
                fn=lambda L:self.chi(self.base.total(L,case),free)
                best=minimize_scalar(fn,method='bounded',bounds=(.001,.009),options={'xatol':1e-11})
                out['model'][case]={'best_chi2':best.fun,'best_L_um':best.x*1000,'first_crossings_um':{level:1000*brentq(lambda L:fn(L)-best.fun-level,best.x,.012) for level in (3.84,6.17,9,25)}}
            result['free_amplitudes' if free else 'fixed_published_Newton']=out
        (HERE/'fit_published_bins.json').write_text(json.dumps(result,indent=2)+'\n')
        return result

if __name__=='__main__':
    if len(sys.argv)>1: extract(sys.argv[1])
    print(json.dumps(FigureFit(Fit('fine')).run(),indent=2))
