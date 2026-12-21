from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import argparse
p=argparse.ArgumentParser(); p.add_argument('--tables',type=Path,required=True);p.add_argument('--out',type=Path,default=Path(__file__).parent); a=p.parse_args()
a.out.mkdir(exist_ok=True,parents=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelcolor':'black','axes.edgecolor':'black','text.color':'black','xtick.color':'black','ytick.color':'black','axes.linewidth':.95,'axes.titleweight':'bold','pdf.fonttype':42,'savefig.facecolor':'white'})
programs=['MHC-I','MHC-II','IFN-gamma','Cytolytic','Checkpoint','Myeloid','TGF/EMT','Proteasome']
labels=[s.replace('gamma','γ') for s in programs]
cancers=['brca','ccrcc','coad','gbm','hnscc','lscc','luad','ov','pdac','ucec']
blue='#0B78B4'; orange='#D95F02'
def save(fig,name):
 for axes in fig.axes:
  for c in axes.collections:c.set_rasterized(False)
 for ext in ['pdf','tiff','png']:
  kw={'dpi':600,'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {'dpi':240} if ext=='png' else {}
  fig.savefig(a.out/f'{name}.{ext}',bbox_inches='tight',pad_inches=.12,**kw)
 plt.close(fig)
def read(n):return pd.read_csv(a.tables/f'{n}.tsv',sep='\t')
# S1 — use all 160 registered comparisons, with explicit original gate status.
d=read('primary_correlations'); assert len(d)==160
cm=LinearSegmentedColormap.from_list('count',['#EFF8FB','#63AFCC','#00668D'])
fig,axs=plt.subplots(2,1,figsize=(10.2,8.8))
fig.subplots_adjust(left=.14,right=.87,bottom=.12,top=.92,hspace=.18)
for i,(ax,l) in enumerate(zip(axs,['proteomics','phosphoproteomics'])):
 t=d[d.comparison_layer==l].set_index(['program_label','cancer']).reindex(pd.MultiIndex.from_product([programs,cancers]))
 z=t.complete_pair_n.to_numpy().reshape(8,10)
 im=ax.pcolormesh(np.arange(11)-.5,np.arange(9)-.5,z,cmap=cm,vmin=0,vmax=130,shading='flat',edgecolors='white',linewidth=1);ax.set_xlim(-.5,9.5);ax.set_ylim(7.5,-.5)
 ax.set_title(['RNA–protein complete pairs','RNA–phosphoprotein complete pairs'][i],loc='left',pad=9,fontsize=14)
 ax.text(-.10,1.035,'ab'[i],transform=ax.transAxes,fontsize=16,fontweight='bold')
 ax.set_xticks(range(10),[s.upper() for s in cancers]);ax.set_yticks(range(8),labels);ax.tick_params(length=0)
 if i==0:ax.tick_params(labelbottom=False)
 for sp in ax.spines.values():sp.set_visible(False)
 ax.set_xticks(np.arange(-.5,10,1),minor=True);ax.set_yticks(np.arange(-.5,8,1),minor=True);ax.grid(which='minor',color='white',linewidth=1.2);ax.tick_params(which='minor',length=0)
 for (y,x),v in np.ndenumerate(z):
  ax.text(x,y,str(int(v)),ha='center',va='center',color='white' if v>=91 else 'black',fontweight='medium',fontsize=10)
  if t.iloc[y*10+x].status!='evaluable':ax.add_patch(Rectangle((x-.465,y-.465),.93,.93,fill=False,edgecolor=orange,linewidth=1.7))
axs[1].set_xlabel('CPTAC cancer cohort',labelpad=9)
cb=fig.colorbar(im,cax=fig.add_axes([.89,.12,.026,.80]),ticks=[0,20,40,60,80,100,120]);cb.set_label('Complete matched pairs (n)')
fig.text(.14,.035,'Orange outline: did not meet the primary n ≥ 20/distinct-value gate.',fontsize=10)
save(fig,'Figure_S1_Coverage')
# S5 — use all 336 source-specific rows, alias order resolved from the supplied source mapping.
d=read('Figure_S5_Source_Resolved');assert len(d)==336
alias=read('Source_Alias')
chk=d.merge(alias,on='source_id',validate='many_to_one')
assert (chk.source_alias_x==chk.source_alias_y).all()
d['alias']=d.source_alias
rows=list(d[['cancer_code','alias','plot_row_number']].drop_duplicates().sort_values('plot_row_number')[['cancer_code','alias']].itertuples(index=False,name=None))
assert len(rows)==14
fig,axs=plt.subplots(1,3,figsize=(14.0,7.9),sharey=True)
fig.subplots_adjust(left=.13,right=.92,bottom=.23,top=.90,wspace=.06)
cm=LinearSegmentedColormap.from_list('signed',['#084B8A','#4295C7','#F8FAFB','#DD7457','#A3112D']);cm.set_bad('#E5E5E5')
for ax,contrast,title in zip(axs,['malignant_minus_immune','malignant_minus_stromal','immune_minus_stromal'],['Malignant − immune','Malignant − stromal','Immune − stromal']):
 t=d[d.contrast==contrast].set_index(['cancer_code','alias','program_label']).reindex(pd.MultiIndex.from_tuples([(c,s,p) for c,s in rows for p in programs]))
 z=t.median_delta.to_numpy().reshape(14,8)
 im=ax.pcolormesh(np.arange(9)-.5,np.arange(15)-.5,np.ma.masked_invalid(z),cmap=cm,norm=TwoSlopeNorm(vmin=-2.5,vcenter=0,vmax=2.5),shading='flat',edgecolors='white',linewidth=.6);ax.set_xlim(-.5,7.5);ax.set_ylim(13.5,-.5)
 ax.set_title(title,pad=12,fontsize=13)
 ax.set_xticks(range(8),labels,rotation=48,ha='right');ax.set_yticks(range(14),[f'{c.upper()} / {s}' for c,s in rows]);ax.tick_params(length=0)
 for sp in ax.spines.values():sp.set_visible(False)
 ax.set_xticks(np.arange(-.5,8,1),minor=True);ax.set_yticks(np.arange(-.5,14,1),minor=True);ax.grid(which='minor',color='white',linewidth=.85);ax.tick_params(which='minor',length=0)
 for (y,x),v in np.ndenumerate(z):
  r=t.iloc[y*8+x]
  if not np.isfinite(v):ax.text(x,y,'×',ha='center',va='center',color='#505050',fontsize=9)
  elif r.within_source_support_window:
   ax.scatter(x,y,s=23,facecolors='black',edgecolors='white',linewidths=.7,zorder=5)
cb=fig.colorbar(im,cax=fig.add_axes([.94,.23,.018,.67]),ticks=[-2,-1,0,1,2]);cb.set_label('Paired-donor median difference')
fig.legend(handles=[Line2D([],[],marker='o',color='none',markerfacecolor='black',markeredgecolor='black',label='Paired n ≥ 6, within-family q < 0.05'),Line2D([],[],marker='x',color='#505050',linestyle='none',label='Not evaluable')],loc='lower center',bbox_to_anchor=(.51,.06),ncol=2,frameon=False,fontsize=11)
save(fig,'Figure_S5_Single_Cell')
