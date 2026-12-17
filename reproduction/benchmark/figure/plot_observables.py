"""Render the paper figure from the smooth diagnostic curves and the rigorous zero bracket."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator

HERE = Path(__file__).resolve().parent
plt.rcParams.update({
    'font.family':'STIXGeneral', 'mathtext.fontset':'stix',
    'font.size':9, 'axes.labelsize':9, 'xtick.labelsize':8, 'ytick.labelsize':8,
    'pdf.fonttype':42, 'ps.fonttype':42, 'axes.linewidth':0.6,
    'axes.edgecolor':'#454545', 'axes.labelcolor':'#171717', 'text.color':'#171717',
    'xtick.direction':'out','ytick.direction':'out','xtick.major.size':3,'ytick.major.size':3,
    'xtick.major.width':0.6, 'ytick.major.width':0.6, 'xtick.minor.size':1.6,
    'lines.solid_capstyle':'round','axes.unicode_minus':True,
})
STIFF, SOFT, TENSOR = '#171717', '#565656', '#252525'

def axes_style(ax, label):
    ax.spines[['top','right']].set_visible(False)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_title(label, loc='left', fontsize=9, fontweight='bold', pad=5)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    args=parser.parse_args()
    cert=json.loads(args.certificate.read_text())
    lo,hi=(float(Fraction(q)) for q in cert['first_root_bracket']['radius'])
    contracted=json.loads((args.certificate.parent/'contracted.json').read_text())
    root_lo,root_hi=map(float,contracted['strict_unique_first_hard_root_bracket'])
    assert lo <= root_lo < root_hi <= hi
    data=np.loadtxt(HERE.parent/'crosscheck/curves.csv',delimiter=',',skiprows=1)
    r,soft,stiff,lensing=data.T
    fig=plt.figure(figsize=(132/25.4,112/25.4))
    gs=fig.add_gridspec(2,2,left=.12,right=.98,top=.94,bottom=.11,
                        hspace=.67,wspace=.54)
    accel=fig.add_subplot(gs[0,0])
    zoom=fig.add_subplot(gs[0,1])
    lens=fig.add_subplot(gs[1,0])
    scale=fig.add_subplot(gs[1,1])
    axes_style(accel,'(a)   Slow-probe acceleration')
    axes_style(zoom,'(b)   First force reversal')
    axes_style(lens,'(c)   Light deflection')
    accel.axhline(0,color='#8b8b8b',lw=.65)
    accel.plot(r,stiff*1e6,color=STIFF,lw=1.65)
    accel.plot(r,soft*1e6,color=SOFT,ls=(0,(4,2)),lw=1.55)
    accel.text(2.08,.75,r'$D_1=3$',color=STIFF,fontsize=9)
    accel.text(2.15,-1.22,r'$D_1=1/12$',color=SOFT,fontsize=9)
    accel.axvspan(root_lo,root_hi,color='#777777',alpha=.13,lw=0,zorder=-1)
    accel.set(xlim=(0,6),ylim=(-2.12,1.03),xticks=[0,2,4,6],
              yticks=[-2,-1,0,1],xlabel=r'Release radius $R$',ylabel=r'$10^6\,a_R^{(1)}/E$')
    zoom.axvspan(root_lo,root_hi,color='#d4d4d4',lw=0)
    zoom.axhline(0,color='#797979',lw=.65)
    zoom.plot(r,stiff*1e8,color=STIFF,lw=1.5)
    for x, side in ((lo,'hard_left'),(hi,'hard_right')):
        bound=cert['first_root_bracket'][side]
        lower,upper=[float(bound[key])*x*1e8 for key in ('lower','upper')]
        zoom.vlines(x,lower,upper,color='#171717',lw=1.0,zorder=4)
        zoom.plot([x,x],[lower,upper],linestyle='none',marker='_',ms=4.5,mew=.8,color='#171717',zorder=4)
    zoom.set(xlim=(4.1,4.7),ylim=(-7,7),xticks=[4.2,4.4,4.6],yticks=[-5,0,5],
             xlabel=r'Release radius $R$',ylabel=r'$10^8\,a_R^{(1)}/E$')
    zoom.text(.95,.91,r'$D_1=3$',transform=zoom.transAxes,ha='right',color=STIFF,fontsize=8.5)
    lens.plot(r,lensing*1e5,color=TENSOR,lw=1.65)
    lens.set(xlim=(0,6),ylim=(0,5),xticks=[0,2,4,6],yticks=[0,2,4],
             xlabel=r'Impact parameter $b$',ylabel=r'$10^5\,\alpha^{(1)}/E$')
    lens.text(.94,.25,'Both stiffnesses',transform=lens.transAxes,ha='right',color=TENSOR,fontsize=8.5)
    axes_style(scale,'(d)   Force magnitude')
    norm=json.loads((HERE.parent/'crosscheck/scales.json').read_text())['N']
    select=r>=0.5
    newton=1/(8*np.pi*norm*r[select]**2)
    scale.semilogy(r[select],newton,color='#555555',ls=':',lw=1.3)
    scale.semilogy(r[select],abs(stiff[select]),color=STIFF,lw=1.5)
    scale.semilogy(r[select],abs(soft[select]),color=SOFT,ls=(0,(4,2)),lw=1.4)
    scale.text(2.5,1.2e-4,'Newtonian',fontsize=8,color='#444444')
    scale.set(xlim=(0,6),ylim=(1e-8,1e-3),xticks=[0,2,4,6],
              xlabel=r'Release radius $R$',ylabel=r'$|a_R^{(1)}|/E$')
    for suffix in ('pdf','png'):
        fig.savefig(HERE/f'finite-radius-observables.{suffix}',dpi=350)
    plt.close(fig)

if __name__=='__main__':
    main()
