"""Regenerates Fig. 3 (uncertainty_propagation.pdf), Fig. 4 (stability_corrected.pdf) and
data/growth_rate_curves_extended.csv.  Run from the python/ directory:
    python make_stability_uncertainty_figures.py
The Fig. 4 sweep takes several minutes (Chebyshev N = 200 on the extended K = +0.3 branch).
"""
import csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from compatible_model import solve, growth_rate
OUT="../figures/"
plt.rcParams.update({"font.size": 9,"axes.labelsize": 9.5,"legend.fontsize": 8,"xtick.labelsize": 8.5,"ytick.labelsize": 8.5,
 "axes.spines.top": False,"axes.spines.right": False,"font.family": "serif","mathtext.fontset": "stix"})
BLUE,ORANGE,GRAY="#1f5fa8","#d1661c","#555555"
# --- stability (extended K=+0.3 compatible sweep)
fig,ax=plt.subplots(1,2,figsize=(7.2,2.9)); out=[]
spec=((0.3,ax[0],-3.4),(-0.3,ax[1],-1.65))
for Kv,a,end in spec:
    for kind,col,st,lab in (("compatible",BLUE,"-","pressure-compatible"),("zero-gradient",ORANGE,"--",r"zero gradient, $p_r=0$")):
        lim = end if (kind=="compatible" or Kv<0) else -2.5
        sol,xs,ys=None,[],[]
        grid=list(np.arange(0,lim-1e-9,-0.1))
        ext=(Kv>0 and kind=="compatible")
        Nn,Ll=(200,40.0) if ext else (80,30.0)
        for l in grid:
            l=float(round(l,3)); sol=solve(Kv,1.5,l,kind,sol,1e-8,L=Ll)
            if sol.status!=0: break
            xs.append(l); ys.append(growth_rate(Kv,kind,sol,N=Nn,L=Ll)); out.append((Kv,kind,l,ys[-1]))
        a.plot(xs,ys,st,color=col,lw=1.6,label=lab)
    a.axhline(0,color=GRAY,lw=0.8)
    a.axvline(1/(2*Kv) if Kv<0 else -3.5,color=GRAY,lw=0.8,ls=":")
    a.set_xlabel(r"$\lambda$"); a.set_ylabel("largest growth rate"); a.set_title(r"$K=%+.1f,\ S=1.5$"%Kv,fontsize=9)
ax[0].legend(frameon=False,loc="upper right"); ax[0].set_ylim(-0.7,0.7)
fig.tight_layout(); fig.savefig(OUT+"stability_corrected.pdf")
csv.writer(open("../data/growth_rate_curves_extended.csv","w",newline="")).writerows([("K","closure","lambda","largest_growth_rate")]+out)
# --- regularity: uncertainty only
fig,ax=plt.subplots(figsize=(3.6,2.8))
e=np.linspace(0,0.3,50)
for r,st,col in ((0.0,"-",BLUE),(0.05,"--",ORANGE),(0.10,":",GRAY)):
    ax.plot(100*e,100*np.sqrt(e**2+r**2),st,color=col,lw=1.6,label=r"$\delta\eta_0/\eta_0=%d\%%$"%round(100*r))
ax.set_xlabel(r"$\delta\Psi_2/\Psi_2$ (%)"); ax.set_ylabel(r"$\delta|\lambda_c|/|\lambda_c|$ (%)"); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(OUT+"uncertainty_propagation.pdf")
print("done")
