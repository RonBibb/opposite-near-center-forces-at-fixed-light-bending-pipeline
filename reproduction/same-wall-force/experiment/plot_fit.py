"""Plot lower-branch laboratory residuals from the two numerical recalculations."""
from apparatus import HERE
import csv, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from scipy.interpolate import PchipInterpolator
from pathlib import Path

def curve(file,case):
    with (HERE/file).open() as f:
        rows=[(float(row["L_um"]),float(row["delta_chi2"])) for row in csv.DictReader(f) if row["case"]==case]
    return np.array(sorted(rows)).T
def main():
    plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
    fig,axes=plt.subplots(1,2,figsize=(8.5,3.6),sharey=True,layout="constrained")
    for ax,case,title in zip(axes,("soft","stiff"),(r"Soft distant wall  $D_1=1/12$",r"Stiff distant wall  $D_1=3$")):
        for file,label,color,style in (("fit_scan_fine.csv","95 runs, free amplitudes","#264e6e","-"),
                ("calibrated_scan.csv","arXiv v1 bins, sphere calibration","#b05227","--")):
            x,y=curve(file,case); sel=x<12; xx=np.linspace(1,8,330)
            ax.plot(xx,PchipInterpolator(x[sel],y[sel])(xx),ls=style,color=color,lw=2.1,label=label)
        ax.axhline(3.84,color=".45",lw=1,ls=":")
        ax.text(7.8,4.4,r"$\Delta\chi^2=3.84$",ha="right",va="bottom",color=".34",fontsize=9)
        ax.set(xlim=(1,8),ylim=(-.3,30),xlabel=r"Interval length $L$ ($\mu$m)",title=title)
        ax.xaxis.set_major_locator(MultipleLocator(1));ax.grid(axis="y",alpha=.18)
    axes[0].set_ylabel(r"$\chi^2(L)-\chi^2_{\rm best}$")
    axes[1].legend(loc="upper left",fontsize=8,frameon=False)
    fig.savefig(HERE/'torsion_fit.pdf');fig.savefig(HERE/'torsion_fit.png',dpi=190)
if __name__=='__main__':main()
