"""Independent floating-point diagnostic for Paper G. This is not a certificate."""
import json
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.optimize import brentq
from scipy.special import j1, spherical_jn

X = 1.4107196860610394
eps = 0.01
decay = np.exp(-2*X)
s0 = 1 - (2*X - 1 + decay)/6
s1 = (5 + (2*X + 1)*decay)/6
s = s0*s1
w0 = 1/(X**2*eps)
w1 = w0/decay

def check(kmax, bins, tol, curve_path=None):
    k = np.linspace(0, kmax, bins + 1)
    k2 = k**2
    def rhs(y, state):
        u, j, v, h = state.reshape(4,-1)
        expy = np.exp(-2*X*y)
        a = np.exp(eps*(1 - expy - y*(1-decay))/12)
        dphi2 = eps*X**2*expy
        return np.stack([j/a**4, k2*a**2*u,
                         a**2*dphi2*h, (2/(3*a**2) + k2/(a**4*dphi2))*v]).ravel()
    # Left Robin condition, unit value. Solve once for both right loads.
    y0 = np.stack([np.ones_like(k), 100*k2, np.ones_like(k), 200/(3*s0)+2*k2*w0/3])
    sol = solve_ivp(rhs,(0,1),y0.ravel(),method='DOP853',
                    rtol=tol,atol=tol*0.01,t_eval=[1.0])
    if not sol.success:
        raise ArithmeticError(sol.message)
    u,j,v,h=sol.y[:,-1].reshape(4,-1)
    tensor=np.zeros_like(k)
    tensor[1:] = k2[1:]**2/(j[1:] + 100*k2[1:]*u[1:])
    response = {}
    radii = np.linspace(0, 6, 301)
    force_curves = {}
    for d1 in (1/12, 3):
        scalar = k2/(h + (200/(3*s1)+2*k2*w1/d1)*v)
        spectrum = (scalar - 6*s*tensor)/(54*np.pi**2*s)
        def accel_per_ER(radius):
            z = k*radius
            weight = np.ones_like(z)
            sel=z!=0
            weight[sel]=3*spherical_jn(1,z[sel])/z[sel]
            return float(simpson(spectrum*weight,x=k))
        grid=np.arange(0,12.05,0.05)
        values = [accel_per_ER(r) for r in grid]
        roots=[brentq(accel_per_ER,lo,hi) for lo,hi,a,b in zip(grid,grid[1:],values,values[1:]) if a*b<0]
        if curve_path is not None:
            force_curves[d1] = [r*accel_per_ER(r) for r in radii]
        response[str(d1)]={'zeros_bracketed_on_sampling_grid':roots,'C':{str(r):accel_per_ER(r) for r in [0,0.5,1,2,3,4,5,6,8,10,12]}}
    if curve_path is not None:
        # tensor equals k^4 G_T, while the line-of-sight lens integral uses k^2 G_T.
        # The integrand at k=0 is zero because J1(0)=0.
        lens_weight = np.zeros_like(k)
        lens_weight[1:] = tensor[1:] / k2[1:]
        lens = [simpson(lens_weight*j1(k*r), x=k)/(2*np.pi) for r in radii]
        np.savetxt(curve_path, np.column_stack([radii, force_curves[1/12], force_curves[3], lens]),
                   header='radius,a_soft_over_E,a_stiff_over_E,alpha_over_E', comments='', delimiter=',')
    return {'kmax':kmax,'bins':bins,'ode_rtol':tol,'result':response}
if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--curves', help='Write the diagnostic curves as CSV')
    args = parser.parse_args()
    print(json.dumps([check(36,3600,2e-10),check(48,9600,3e-12,args.curves)],indent=2))
