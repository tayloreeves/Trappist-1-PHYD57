"""Population A: reproduce the figures from the three original CSVs.
Usage: python plot_population_A.py /path/to/csv_directory
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(".")
out=Path(__file__).resolve().parent
a=pd.read_csv(root/"mc_benchmark.csv").set_index("sample_id").sort_index()
b=pd.read_csv(root/"mc_gaussian_10yr.csv").set_index("sample_id").sort_index()
s=pd.read_csv(root/"mc_gaussian_samples.csv").set_index("sample_id").sort_index()
assert a.index.is_unique and b.index.is_unique and s.index.is_unique
assert a.index.equals(b.index) and a.index.equals(s.index)
assert (a.numerical_valid==1).all() and (b.numerical_valid==1).all()
assert np.array_equal(a.initial_sep_hill,b.initial_sep_hill)
assert (b.min_sep_hill<=a.min_sep_hill).all()
plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,"axes.labelsize":11,"figure.dpi":120,"savefig.dpi":240})
def save(fig,name):
    fig.tight_layout()
    fig.savefig(out/(name+".png"),bbox_inches="tight",facecolor="white")
    plt.close(fig)

# 1. Distribution
fig,ax=plt.subplots(figsize=(8,4.6))
bins=np.linspace(min(b.min_sep_hill),max(a.min_sep_hill),42)
for d,lab in [(a,"0.1 yr"),(b,"10 yr")]:
    ax.hist(d.min_sep_hill,bins=bins,alpha=.55,label=f"{lab} (mean {d.min_sep_hill.mean():.3f})")
ax.set(xlabel="Minimum planet-pair separation / instantaneous mutual Hill radius",ylabel="Number of systems",title="Population A: closest planetary approaches")
ax.legend(frameon=False); ax.grid(axis="y",alpha=.15)
save(fig,"01_hill_distribution")

# 2. Paired comparison
fig,ax=plt.subplots(figsize=(6.6,5.4))
ax.scatter(a.min_sep_hill,b.min_sep_hill,s=9,alpha=.24,edgecolors="none")
lo=min(b.min_sep_hill.min(),a.min_sep_hill.min())-.025
hi=max(b.min_sep_hill.max(),a.min_sep_hill.max())+.025
ax.plot([lo,hi],[lo,hi],"k--",lw=1,label="Equal minimum separation")
ax.set(xlim=(lo,hi),ylim=(lo,hi),aspect="equal",xlabel="Minimum separation at 0.1 yr (Hill units)",ylabel="Minimum separation at 10 yr (Hill units)",title="Same 4,096 configurations, longer integration")
ax.legend(frameon=False,loc="upper left")
ax.text(.98,.04,f"All 4,096 below equality\nMean decrease: {(a.min_sep_hill-b.min_sep_hill).mean():.4f}",ha="right",va="bottom",transform=ax.transAxes,fontsize=10)
save(fig,"02_paired_comparison")

# 3. Pair counts (all 21)
pairs=[(i,j) for i in range(1,8) for j in range(i+1,8)]
names=[f"{chr(97+i)}–{chr(97+j)}" for i,j in pairs]
counts=b.groupby(["min_hill_i","min_hill_j"]).size().reindex(pd.MultiIndex.from_tuples(pairs),fill_value=0)
fig,ax=plt.subplots(figsize=(9,4.4))
ax.bar(names,counts)
ax.set(xlabel="Planet pair",ylabel="Systems in which pair attained global minimum",title="Which pair came closest? (10-year run)",ylim=(0,4500))
ax.tick_params(axis="x",rotation=60)
ax.text(pairs.index((5,6)),4096+90,"4,096",ha="center",fontweight="bold")
ax.grid(axis="y",alpha=.15)
save(fig,"03_closest_pair")

# 4. Correlation between input and output
r=s.corrwith(b.min_sep_hill)
mat=r.to_numpy().reshape(7,5)
fig,ax=plt.subplots(figsize=(7.3,5.3))
im=ax.imshow(mat,cmap="RdBu_r",norm=TwoSlopeNorm(vmin=-1,vcenter=0,vmax=1),aspect="auto")
for i in range(7):
    for j in range(5):
        val=mat[i,j]
        ax.text(j,i,f"{val:+.2f}",ha="center",va="center",color="white" if abs(val)>.55 else "black",fontsize=10)
ax.set_xticks(range(5),[r"$m/M_\star$",r"$P$",r"$t_0$",r"$e\cos\omega$",r"$e\sin\omega$"])
ax.set_yticks(range(7),list("bcdefgh"))
ax.set(ylabel="Planet",title="Initial parameters vs. 10-year minimum Hill separation")
fig.colorbar(im,ax=ax,label="Pearson correlation r",shrink=.87)
save(fig,"04_parameter_correlations")

# 5. Two strongest associations
fig,axs=plt.subplots(1,2,figsize=(10,4.6),sharey=True)
for ax,col,label in zip(axs,["f_ecosw","g_ecosw"],["f","g"]):
    x=s[col].to_numpy()
    y=b.min_sep_hill.to_numpy()
    ax.scatter(x,y,s=7,alpha=.18,edgecolors="none")
    z=np.linspace(x.min(),x.max(),200)
    ax.plot(z,np.polyval(np.polyfit(x,y,1),z),color="black",lw=1.5)
    ax.set(xlabel=rf"Initial $e_{label}\cos\omega_{label}$",title=f"Planet {label}: r = {r[col]:+.3f}")
    ax.grid(alpha=.13)
axs[0].set_ylabel("10-year minimum separation (Hill units)")
fig.suptitle("Strongest marginal associations in the Gaussian ensemble")
save(fig,"05_eccentricity_associations")

# 6. Endpoint energy errors (not maximum along trajectory)
fig,ax=plt.subplots(figsize=(7.5,4.5))
vals=np.concatenate([a.relative_energy_error,b.relative_energy_error])
bins=np.logspace(np.log10(vals.min()),np.log10(vals.max())+.01,40)
for d,lab in [(a,"0.1 yr"),(b,"10 yr")]:
    ax.hist(d.relative_energy_error,bins=bins,alpha=.55,label=lab)
ax.set(xscale="log",xlabel=r"Absolute relative endpoint energy error $|E(T)-E(0)|/|E(0)|$",ylabel="Number of systems",title="Numerical energy conservation")
ax.legend(frameon=False); ax.grid(axis="y",alpha=.15)
save(fig,"06_energy_errors")

# 7. Closest approach timing
t=b.min_hill_step*b.dt_yr
fig,ax=plt.subplots(figsize=(7.7,4.4))
ax.hist(t,bins=np.linspace(0,10,101))
ax.set(xlabel="Time of recorded minimum Hill separation (yr)",ylabel="Number of systems",title="Timing of closest approaches (10-year run)")
ax.grid(axis="y",alpha=.15)
save(fig,"07_closest_approach_time")

# Summary tables
rows=[]
for d,T in [(a,.1),(b,10.)]:
    rows.append(dict(horizon_yr=T,n=len(d),survivors=int(d.censored.sum()),flagged=int((d["flags"]!=0).sum()),
      min_hill=d.min_sep_hill.min(),mean_hill=d.min_sep_hill.mean(),sd_hill=d.min_sep_hill.std(),
      median_hill=d.min_sep_hill.median(),max_hill=d.min_sep_hill.max(),mean_endpoint_energy_error=d.relative_energy_error.mean(),
      max_endpoint_energy_error=d.relative_energy_error.max()))
pd.DataFrame(rows).to_csv(out/"run_summary.csv",index=False)
r.rename("pearson_r").sort_values(key=abs,ascending=False).to_csv(out/"parameter_correlations.csv")
pd.DataFrame({"min_hill_0p1yr":a.min_sep_hill,"min_hill_10yr":b.min_sep_hill,
              "decrease":a.min_sep_hill-b.min_sep_hill,"min_time_10yr":t}).to_csv(out/"paired_results.csv")
