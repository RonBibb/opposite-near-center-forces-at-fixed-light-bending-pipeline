"""Plot the model's positive-curvature domain and numerical transition curve."""
from pathlib import Path
import numpy as np
from plot_observables import plt, SOFT, STIFF
base=Path(__file__).resolve().parent
curve=np.loadtxt(base.parent/'crosscheck/critical-curve.csv',delimiter=',',skiprows=1)
fig,ax=plt.subplots(figsize=(5,2.85),layout='constrained')
threshold=curve[0,0]
ax.axvspan(threshold,6,color='#eeeeee')
ax.axvline(threshold,color='#777',lw=.75,ls=':')
ax.plot([2.15,3.75],[2.15,3.75],color='#888',ls='--',lw=.9)
ax.plot([2.405,2.440],[2.405,2.440],color='black',lw=3)
ax.annotate('Equal-stiffness zero',xy=(2.42,2.42),xytext=(2.19,1.55),
            arrowprops={'arrowstyle':'-','color':'#555','lw':.75},fontsize=8)
ax.plot(*curve.T,color='#292929',lw=1.35)
ax.text(4.72,curve[-1,1]+.17,r'$D_{1,c}(D_0)$',fontsize=9)
ax.scatter([3],[3],marker='^',color=STIFF,s=28,zorder=5)
ax.scatter([3],[1/12],marker='v',color=SOFT,s=28,zorder=5)
ax.annotate('Outward example',(3,3),xytext=(3.40,2.72),va='center',fontsize=8,color=STIFF,
            arrowprops={'arrowstyle':'-','color':STIFF,'lw':.65,'shrinkB':4})
ax.annotate('Inward example',(3,1/12),xytext=(3.24,.18),fontsize=8,color=SOFT)
ax.text(4.48,3.47,'Both walls convex',fontsize=8,color='#494949')
ax.text(5.1,2.57,'Outward',fontsize=9,color=STIFF)
ax.text(5.1,.78,'Inward',fontsize=9,color=SOFT)
ax.set(xlim=(2.15,6),ylim=(-.1,3.85),xlabel=r'Receiving boundary stiffness $D_0$',
       ylabel=r'Source boundary stiffness $D_1$',yticks=[0,1,2,3])
ax.spines[['top','right']].set_visible(False)
fig.savefig(base/'two-wall-curvature-map.pdf')
