"""Numerical check using midpoint Wronskian matching and Gauss--Legendre quadrature."""
import numpy as np, json,glob,math
from fractions import Fraction as Q
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.special import j1, spherical_jn
from pathlib import Path
root = Path(__file__).resolve().parent
b10, scans = root / 'beta10', root / 'coupling-thresholds'
read=lambda d,p:json.loads((d/p).read_text())
rec=read(scans,'refined.json'); grid=read(scans,'derivative_bounds.json')['boxes']
def fixed(aa): return [Q(aa[x]) for x in ('lower','upper')]
def contains(val,box):
    l,h=fixed(box)
    assert float(l)<val<float(h),(float(l),val,float(h))
assert [(b['low'],b['high']) for b in grid]==[(i,i+1) for i in range(10,100)]
for idx,name in enumerate(['center','four']):
    lo,hi=map(Q,rec['brackets'][str(idx*4)]['beta'])
    assert lo//1==hi//1
    box=grid[int(lo)-10]
    m,M=fixed(box[name]); allm=min(fixed(g[name])[0] for g in grid)
    assert allm > 0
    neglo,neghi=fixed(rec['reported_point_witnesses'][str(lo)]['force'][idx])
    poslo,poshi=fixed(rec['reported_point_witnesses'][str(hi)]['force'][idx])
    assert neghi<0<poslo 
    a=max(lo-neghi/M,hi-poshi/m); b=min(lo-neglo/m,hi-poslo/M)
    print(name,'minimum slope',float(allm),'root interval',float(a),float(b),'by endpoint MVT')
    assert [math.floor(a*1000),math.ceil(b*1000)]==read(scans,'contracted.json')['root_bounds'][name]
X=1.4107196860610394; eps=0.01; eta=np.exp(-2*X)
def H(y): return eps*(2*X*np.exp(-2*X*y)+eta-1)/12
def phi2(y): return X*X*eps*np.exp(-2*X*y)
def each(nstep,kmax,nquad):
    x,wt=leggauss(nquad)
    div=np.r_[0,.1,.25,.5,np.arange(1,kmax+1)]
    w=(np.diff(div)[:,None]*wt[None,:]/2).ravel()
    k=(div[:-1,None]+np.diff(div)[:,None]*(1+x[None,:])/2).ravel()
    k2=k**2
    win=3*spherical_jn(1,4*k)/(4*k)
    def potential(y):
        a=np.exp(eps*(1-np.exp(-2*X*y)-y*(1-eta))/12)
        kinetic=k2/a**2
        return np.stack([kinetic-2*phi2(y)/3+4*H(y)**2,kinetic+phi2(y)+(X-H(y))**2])[:,None,:]
    def inward(b):
        h=(0.5-b)/nstep
        A=np.stack([np.ones((2,len(k))),np.zeros((2,len(k)))],1)
        J=np.stack([np.zeros((2,len(k))),np.ones((2,len(k)))],1)
        for z in range(nstep):
            p=potential(b+z*h); q=potential(b+(z+.5)*h); r=potential(b+(z+1)*h)
            k1=J; g1=p*A
            k2a=J+h*g1/2; g2=q*(A+h*k1/2)
            k3=J+h*g2/2; g3=q*(A+h*k2a/2)
            k4=J+h*g3; g4=r*(A+h*k3)
            A=A+(h/6)*(k1+2*(k2a+k3)+k4)
            J=J+(h/6)*(g1+2*(g2+g3)+g4)
        return A,J
    (al,jl),(ar,jr)=inward(0),inward(1)
    def coeff(beta,D0=3.,D1=3.):
        def initial(i,D):
            sig=2*i-1; ni=1+sig*2*beta*H(i)
            return np.stack([2*H(i)-sig*beta*k2,X-H(i)-sig*(2*beta*phi2(i)/(3*ni)+2*k2/D)]),ni
        pl,nl=initial(0,D0);pr,nr=initial(1,D1)
        L=al[:,0]+pl*al[:,1];Lp=jl[:,0]+pl*jl[:,1]
        R=ar[:,0]+pr*ar[:,1];Rp=jr[:,0]+pr*jr[:,1]
        inv_wronskian=1/(Lp*R-Rp*L)
        T=inv_wronskian[0]
        S=inv_wronskian[1]*np.sqrt(phi2(0)*phi2(1))
        weighted=w*k2*(S/(nl*nr)-6*k2*T)/(54*np.pi**2)
        return np.array([np.sum(weighted),np.dot(weighted,win),np.dot(w,k2*S),np.dot(w,k**3*T)/(4*np.pi)])
    roots=[brentq(lambda t:coeff(t)[i],10,100) for i in range(2)]
    print('RK4 half steps, kmax, Legendre order',nstep,kmax,nquad,'roots',roots)
    for d0,d1,label in [(3,1/12,'D0=3,D1=1/12'),(3,3,'D0=3,D1=3'),(2.44,2.44,'D0=D1=2.440'),(3,np.inf,'D0=3,D1=inf'),(np.inf,np.inf,'D0=D1=inf')]:
        values=coeff(10,d0,d1)
        print('beta10',label,values[:2] if d1 in (3,1/12) else values[:1], 'scalar',values[2])
        for q in ['certified.json','refined.json']:
            data=read(b10,q)
            for i,rad in enumerate(['0','4']):
                if label in data['results_by_radius'][rad]:
                    contains(values[i],data['results_by_radius'][rad][label]['outward_acceleration_per_energy_per_radius'])
            contains(values[2],data['results_by_radius']['0'][label]['scalar_force_moment'])
            contains(values[3],data['inward_lensing_slope_per_energy'])
    for q in ['certified.json','refined.json']:
        for x,row in read(scans,q)['reported_point_witnesses'].items():
            y=coeff(float(Q(x)))
            for i in (0,1): contains(y[i],row['force'][i])
            if q=='refined.json': print('beta',float(Q(x)),y[:2])
    for g in grid:
        for b in (g['low'],g['low']+.5,g['high']):
            dy=coeff(b+1j*1e-20).imag*1e20
            contains(dy[0],g['center']); contains(dy[1],g['four'])
    print('All diagnostics inside enclosures')
each(100,42,16)
each(200,56,24)
