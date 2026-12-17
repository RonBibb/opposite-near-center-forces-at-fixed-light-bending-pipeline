"""Compare the identical unsigned single-Yukawa benchmark and test lower-branch stability."""
from published_figure_check import FigureFit,Fit,np,HERE,minimize_scalar,brentq
from scipy.stats import norm
import json

def alpha_stats(chi,newt,y):
    fn=lambda a:chi(newt+a*y)
    m=minimize_scalar(fn,bounds=(-4,6),method='bounded')
    lo=brentq(lambda a:fn(a)-m.fun-1,m.x-10,m.x)
    hi=brentq(lambda a:fn(a)-m.fun-1,m.x,m.x+10)
    sd=(hi-lo)/2
    return m.x,sd

def main():
    f=Fit('fine');b=FigureFit(f)
    src={'Lee_Published_GR_strength_range_um':38.6,'Table_11_4_at_40um':{'alpha_hat':.394,'sigma':.286}}
    for tag,chi in [('unbinned_floating',f.chisq),('figure_floating',lambda t:b.chi(t,True)),
                    ('figure_fixed',lambda t:b.chi(t,False))]:
        def p(lam):
            a,s=alpha_stats(chi,f.newt,f.term(lam))
            return norm.cdf((1-a)/s)-norm.cdf((-1-a)/s)-.95
        r=brentq(p,.032,.05)
        a,s=alpha_stats(chi,f.newt,f.term(.04))
        src[tag]={'lambda_at_95percent_abs_alpha_lt_1_um':1000*r,'alpha_hat_40um':a,'sigma_40um':s}
    # Isolated published 18th-harmonic points are identifiable from separation alone.
    # Measure the observed source-to-source horizontal displacement for all bins having
    # exactly one thesis run within 10 um of its center, no close neighbor ambiguity.
    obs=b.obs[1]; s,y,e,N=obs
    pairs=[]
    for i,gap in enumerate(s):
        match=np.flatnonzero(abs(f.gap*1000-gap)<10)
        if len(match)==1 and gap>150:
            j=match[0]
            pairs.append([float(gap),float(f.gap[j]*1000),float(y[i]),float(f.data[1,j])])
    diff=np.array(pairs)
    src['isolated_18w_bins']={'count':len(pairs),'median_gap_difference_um':float(np.median(diff[:,0]-diff[:,1])),
        'range_gap_difference_um':[float(x) for x in (min(diff[:,0]-diff[:,1]),max(diff[:,0]-diff[:,1]))],
        'median_amplitude_ratio':float(np.median(diff[:,2]/diff[:,3])),'pairs':pairs}
    (HERE/'controls.json').write_text(json.dumps(src,indent=2)+'\n')
    print({k:v for k,v in src.items() if k!='isolated_18w_bins'})
if __name__=='__main__':main()
