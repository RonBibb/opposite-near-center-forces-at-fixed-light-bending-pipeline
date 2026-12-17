"""Independent finite-cutoff, double-precision diagnostic. Values are not bounds."""
import argparse
import json
import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.special import spherical_jn
from scipy.optimize import brentq

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--beta', type=float, choices=[10,100],default=10)
beta = parser.parse_args().beta
x, eps = 1.4107196860610394, .01
def H(y):
    return eps * (2*x*np.exp(-2*x*y) - 1 + np.exp(-2*x))/12
s0, s1 = 1-2*beta*H(0), 1+2*beta*H(1)
s = s0*s1
w0, w1 = 1/(x*x*eps), np.exp(2*x)/(x*x*eps)
def check(kmax, bins):
    k = np.linspace(0,kmax,bins+1)
    # Tensor left-normalized solution and both scalar fundamental columns.
    def rhs(y,state):
        u,j,v,h,z,g = state.reshape(6,-1)
        dec = np.exp(-2*x*y)
        a = np.exp(eps*(1-dec-y*(1-np.exp(-2*x)))/12)
        f = a*a*x*x*eps*dec
        q = 2/(3*a*a) + k*k/(a**4*x*x*eps*dec)
        return np.stack((j/a**4,k*k*a*a*u,f*h,q*v,f*g,q*z)).ravel()
    one,zero=np.ones_like(k),np.zeros_like(k)
    ini = np.stack((one,beta*k*k,one,zero,zero,one))
    sol=solve_ivp(rhs,(0.,1.),ini.ravel(),method='DOP853',atol=1e-12,rtol=1e-10,t_eval=[1])
    assert sol.success
    u,j,m11,m21,m12,m22=sol.y[:,-1].reshape(6,-1)
    t=np.zeros_like(k)
    t[1:]=k[1:]**4/(j[1:]+beta*k[1:]**2*u[1:])
    W4=np.ones_like(k)
    W4[1:]=3*spherical_jn(1,4*k[1:])/(4*k[1:])
    def forces(d0,d1):
        l=2*beta/(3*s0)+2*k*k*w0/d0
        r=2*beta/(3*s1)+2*k*k*w1/d1
        scalar=k*k/(m21+m22*l+r*(m11+m12*l))
        f=(scalar-6*s*t)/(54*np.pi**2*s)
        return dict(C=float(simpson(f,x=k)),F4=float(simpson(f*W4,x=k)))
    result={}
    for d0,d1 in [(3,1/12),(3,3),(2.44,2.44),(3,np.inf),(np.inf,np.inf)]:
        result[str((d0,d1))]=forces(d0,d1)
    if forces(3,np.inf)['C']>0:
        result['estimated_critical_at_D0_3']=brentq(lambda d:forces(3,d)['C'],.01,1e8)
    return result
print(json.dumps({str(k):check(k,b) for k,b in [(32,1600),(48,3200)]},indent=2))
