"""Numerical diagnostics in interval units. Positive acceleration points outward."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.integrate import quad, solve_ivp, simpson
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from crosscheck import X, eps, decay, s0, s1, s, w0, w1

directory = Path(__file__).resolve().parent
def coefficients(y):
    z = np.exp(-2*X*y)
    a = np.exp(eps*(1-z-y*(1-decay))/12)
    gradient2 = eps*X**2*z
    return a, 1/(a*a*gradient2), 2/(3*a*a), 1/(a**4*gradient2)

def scalar_mass(d1, cells):
    # Linear elements with midpoint stiffness and lumped volume/trace masses.
    dx = 1/cells
    _, p, q, w = coefficients((np.arange(cells)+0.5)*dx)
    diagonal = np.zeros(cells+1)
    mass = np.zeros(cells+1)
    for part in (slice(None,-1),slice(1,None)):
        diagonal[part] += p/dx + q*dx/2
        mass[part] += w*dx/2
    diagonal[[0,-1]] += [200/(3*s0),200/(3*s1)]
    mass[[0,-1]] += [2*w0/3,2*w1/d1]
    eig = eigh_tridiagonal(diagonal/mass,-p/dx/np.sqrt(mass[:-1]*mass[1:]),
                           select='i',select_range=(0,0),eigvals_only=True,lapack_driver='stebz',tol=1e-12)[0]
    return np.sqrt(eig)

def shoot(d1, estimate):
    def residual(mu):
        def rhs(y, state):
            _, p, q, w = coefficients(y)
            v, j = state
            return [j/p,(q-mu**2*w)*v]
        initial = [1, 200/(3*s0)-mu**2*2*w0/3]
        sol = solve_ivp(rhs,(0,1),initial,method='DOP853',rtol=1e-12,atol=1e-14)
        if not sol.success: raise RuntimeError(sol.message)
        v,j = sol.y[:,-1]
        return j+(200/(3*s1)-mu**2*2*w1/d1)*v
    return brentq(residual,0.98*estimate,1.02*estimate,xtol=1e-14)

def critical_curve(kmax, bins, tolerance):
    k = np.linspace(0,kmax,bins+1)
    k2 = k*k
    # Propagate the tensor solution and both original scalar columns; insert loads afterward.
    def rhs(y,state):
        a,p,q,w = coefficients(y)
        u,j,v0,j0,v1,j1 = state.reshape(6,-1)
        return np.stack([j/a**4,k2*a*a*u,j0/p,(q+k2*w)*v0,j1/p,(q+k2*w)*v1]).ravel()
    zero,one = np.zeros_like(k),np.ones_like(k)
    initial = np.stack([one,100*k2,one,zero,zero,one])
    sol = solve_ivp(rhs,(0,1),initial.ravel(),method='DOP853',rtol=tolerance,atol=tolerance*0.01,t_eval=[1])
    if not sol.success: raise RuntimeError(sol.message)
    u,j,m00,m10,m01,m11 = sol.y[:,-1].reshape(6,-1)
    tensor=np.zeros_like(k)
    tensor[1:]=k2[1:]**2/(j[1:]+100*k2[1:]*u[1:])
    target=6*s*simpson(tensor,x=k)
    def moment(d0,d1):
        l0=200/(3*s0)+2*w0*k2/d0
        l1=200/(3*s1)+2*w1*k2/d1
        return simpson(k2/(m10+m11*l0+l1*(m00+m01*l0)),x=k)-target
    receivers=np.r_[2*X,np.linspace(2.83,6,81),3.0]
    receivers=np.unique(receivers)
    return np.array([(r,brentq(lambda d: moment(r,d),1e-4,r)) for r in receivers])

if __name__=="__main__":
    norm=200+quad(lambda y: coefficients(y)[0]**2,0,1)[0]
    curves=np.genfromtxt(directory/'curves.csv',delimiter=',',names=True)
    index=np.flatnonzero(curves['radius']==2).item()
    newton=1/(8*np.pi*norm*4)
    result={'N':norm,'newton_magnitude_per_E_at_2':newton,
            'signed_ratios_at_2':{key:float(curves[key][index]/newton) for key in ('a_soft_over_E','a_stiff_over_E')},'scalar':{}}
    for d1 in (1/12,3):
        estimates=[scalar_mass(d1,n) for n in (64,128,256,512)]
        mu=shoot(d1,estimates[-1])
        assert abs(mu-estimates[-1]) < 2e-6
        result['scalar'][str(d1)]={'cells':[64,128,256,512],'lowest_mass_fem':estimates,'mass_shooting':mu,'range':1/mu}
    coarse=critical_curve(30,1200,1e-9)
    fine=critical_curve(45,3600,3e-11)
    result['curve_max_change']=float(np.max(abs(coarse[:,1]-fine[:,1])))
    result['D1_critical_at_D0_3']=float(fine[fine[:,0]==3][0,1])
    np.savetxt(directory/'critical-curve.csv',fine,header='D0,D1_critical',comments='',delimiter=',')
    print(json.dumps(result,indent=2))
