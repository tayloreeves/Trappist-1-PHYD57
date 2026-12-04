import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from scipy.stats import spearmanr
from pathlib import Path
import sys
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path('lyapunov_results');out.mkdir(parents=True,exist_ok=True)
g=pd.read_csv(root/'fg_grid_64.csv'); h=pd.read_csv(root/'fg_map_1yr.csv'); l=pd.read_csv(root/'fg_lyapunov_1yr.csv')
d=g.merge(h,on='sample_id',validate='one_to_one').merge(l,on='sample_id',validate='one_to_one',suffixes=('_hill','_lyap'))
assert len(d)==len(g)==len(h)==len(l)==4096
assert (d.complete.eq(1)&d.numerical_valid_lyap.eq(1)).all()
a=d.min_sep_hill_hill;b=d.ftle_per_yr
xs=np.sort(d.f_ecosw.unique());ys=np.sort(d.g_ecosw.unique());assert len(xs)==len(ys)==64
plt.rcParams.update({'font.size':10,'axes.titlesize':12,'figure.dpi':130})
def draw(ax,col,title,label,cmap='viridis',vmin=None,vmax=None,mark=True):
    mat=d.pivot(index='g_ecosw',columns='f_ecosw',values=col).reindex(index=ys,columns=xs).to_numpy()
    im=ax.pcolormesh(xs,ys,mat,shading='nearest',cmap=cmap,vmin=vmin,vmax=vmax)
    ax.set(xlabel=r'Planet f: initial $e_f\cos\omega_f$',ylabel=r'Planet g: initial $e_g\cos\omega_g$',title=title,aspect='equal')
    ax.scatter(-.0084,.0038,marker='P',s=65,facecolor='white',edgecolor='black',linewidth=.8,label='Nominal configuration')
    ax.add_patch(Ellipse((-.0084,.0038),2*np.sqrt(5.991)*.00130,2*np.sqrt(5.991)*.00112,fill=False,edgecolor='white',linewidth=1.1))
    if mark:
        for idx,m,lab in [(a.idxmin(),'v','Minimum Hill separation'),(b.idxmax(),'*','Maximum FTLE')]:
            ax.scatter(d.loc[idx,'f_ecosw'],d.loc[idx,'g_ecosw'],marker=m,s=75,facecolor='#e8e8e8' if m=='v' else 'white',edgecolor='black',linewidth=1.0,label=lab)
    ax.figure.colorbar(im,ax=ax,label=label,shrink=.84)
    return im

def save(fig,name):
    fig.savefig(out/name,dpi=230,bbox_inches='tight',facecolor='white');plt.close(fig)
fig,ax=plt.subplots(figsize=(8,6.7),layout='constrained')
draw(ax,'ftle_per_yr','One-year finite-time Lyapunov map',r'Directional FTLE (yr$^{-1}$)','magma')
ax.legend(loc='upper right',fontsize=8,facecolor='white',framealpha=.95)
save(fig,'01_lyapunov_map.png')
fig,axs=plt.subplots(1,2,figsize=(13,5.7),layout='constrained')
draw(axs[0],'min_sep_hill_hill','A | Minimum Hill separation','Minimum separation / mutual Hill radius')
draw(axs[1],'ftle_per_yr','B | Finite-time dynamical sensitivity',r'Directional FTLE (yr$^{-1}$)','magma')
handles,labels=axs[1].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=3,fontsize=9)
fig.suptitle('Same 4,096 initial conditions • 1-year integrations')
save(fig,'02_hill_vs_lyapunov_maps.png')
fig,ax=plt.subplots(figsize=(8,5.6),layout='constrained')
ax.scatter(a,b,s=10,alpha=.30,edgecolors='none');ax.scatter(a.loc[a.idxmin()],b.loc[a.idxmin()],marker='v',s=100,edgecolor='black',label='Minimum Hill separation');ax.scatter(a.loc[b.idxmax()],b.loc[b.idxmax()],marker='*',s=150,edgecolor='black',label='Maximum FTLE');ax.set(xlabel='Minimum separation / instantaneous mutual Hill radius',ylabel=r'Directional FTLE (yr$^{-1}$)',title='Proximity and finite-time sensitivity are distinct diagnostics');ax.grid(alpha=.2);ax.legend(title=f'Pearson r = {a.corr(b):.3f}; Spearman ρ = {spearmanr(a,b).statistic:.3f}');save(fig,'03_hill_vs_lyapunov_scatter.png')
fig,ax=plt.subplots(figsize=(8,5.6),layout='constrained');ax.hist(b,bins=65,edgecolor='white');ax.axvline(b.median(),linestyle='--',color='black',label=f'Median = {b.median():.3f}');ax.set(xlabel=r'Directional FTLE (yr$^{-1}$)',ylabel='Grid configurations',title='Distribution of one-year finite-time Lyapunov estimates');ax.legend();save(fig,'04_lyapunov_distribution.png')
fig,ax=plt.subplots(figsize=(8,6.7),layout='constrained');draw(ax,'ftle_per_yr','Finite-time sensitivity | central 90% colour range',r'Directional FTLE (yr$^{-1}$)','magma',b.quantile(.05),b.quantile(.95),False);ax.text(.02,.02,'Colour scale clipped at 5th and 95th percentiles',transform=ax.transAxes,fontsize=8,bbox=dict(facecolor='white',alpha=.9,edgecolor='none'));save(fig,'05_lyapunov_contrast_map.png')
d[['sample_id','f_ecosw','g_ecosw','min_sep_hill_hill','min_sep_hill_lyap','ftle_per_yr','log_growth','complete','base_code','shadow_code','flags_lyap','endpoint_energy_error']].to_csv(out/'matched_lyapunov_results.csv',index=False)
summary={'systems':len(d),'minimum_ftle_per_yr':b.min(),'maximum_ftle_per_yr':b.max(),'mean_ftle_per_yr':b.mean(),'median_ftle_per_yr':b.median(),'sd_ftle_per_yr':b.std(),'pearson_r':a.corr(b),'spearman_rho':spearmanr(a,b).statistic,'max_hill_difference':(a-d.min_sep_hill_lyap).abs().max()}
pd.Series(summary,name='value').to_csv(out/'summary.csv')
print(summary)
