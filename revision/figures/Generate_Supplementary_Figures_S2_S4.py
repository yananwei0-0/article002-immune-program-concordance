from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import Rectangle
P=Path(__file__).resolve().parent;F=P/'Figures'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelcolor':'black','axes.edgecolor':'black','text.color':'black','xtick.color':'black','ytick.color':'black','axes.linewidth':1,'axes.titleweight':'bold','pdf.fonttype':42,'savefig.facecolor':'white'})
programs=['MHC-I','MHC-II','IFN-gamma','Cytolytic','Checkpoint','Myeloid','TGF/EMT','Proteasome'];labs=[s.replace('gamma','γ') for s in programs]
cm=LinearSegmentedColormap.from_list('signed',['#084B8A','#4295C7','#F8FAFB','#DD7457','#A3112D']);cm.set_bad('#E5E5E5')
def read(n):return pd.read_csv(P/'Supplementary_Tables'/f'{n}.tsv',sep='\t')
def save(fig,n):
 for a in fig.axes:
  for c in a.collections:c.set_rasterized(False)
 for ext in ['pdf','tiff','png']:
  kw={'dpi':600,'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {'dpi':220} if ext=='png' else {}
  fig.savefig(F/f'{n}.{ext}',bbox_inches='tight',pad_inches=.12,**kw)
 plt.close(fig)
def mesh(ax,z,norm):
 m,n=z.shape; im=ax.pcolormesh(np.arange(n+1)-.5,np.arange(m+1)-.5,np.ma.masked_invalid(z),cmap=cm,norm=norm,shading='flat',edgecolors='white',linewidth=.45)
 ax.set(xlim=(-.5,n-.5),ylim=(m-.5,-.5));ax.tick_params(length=0)
 for s in ax.spines.values():s.set_visible(False)
 return im
# S2: retain linear-residual FDR support definition; no rank analysis is substituted.
d=read('S5_ResidualContext');assert len(d)==640
layers=['proteomics','phosphoproteomics'];ctx=['estimate_tumor_purity','estimate_immune_score','cibersort_t_cell','cibersort_myeloid'];short=['Purity','Immune score','T cell','Myeloid']
q=d[(d.linear_status=='evaluable')&(d.linear_q_value_bh<.05)]
a=q.groupby(['program_label','comparison_layer','context_variable']).linear_rho.agg(['size','median'])
fig,ax=plt.subplots(figsize=(10.8,6.2));fig.subplots_adjust(left=.15,right=.86,top=.83,bottom=.16)
norm=TwoSlopeNorm(vmin=-.5,vcenter=0,vmax=.5)
for j,p in enumerate(programs):
 for k,(l,c) in enumerate([(l,c) for l in layers for c in ctx]):
  if (p,l,c) in a.index:
   n,v=a.loc[(p,l,c),['size','median']]
   ax.scatter(k,j,s=n*220,c=[v],cmap=cm,norm=norm,edgecolors='black',linewidths=.75,zorder=3)
   ax.text(k,j,str(int(n)),ha='center',va='center',fontweight='bold',color='white' if abs(v)>.25 else 'black',fontsize=11)
ax.axvline(3.5,color='black',lw=1.1);ax.set_xticks(range(8),short*2,rotation=25,ha='right');ax.set_yticks(range(8),labs);ax.set(xlim=(-.5,7.5),ylim=(7.5,-.5));ax.tick_params(length=0);ax.grid(color='#D9E0E5',linewidth=.7);ax.set_axisbelow(True)
for s in ax.spines.values():s.set_visible(False)
ax.text(1.5,1.06,'Protein (P)',transform=ax.get_xaxis_transform(),ha='center',fontweight='bold',fontsize=13)
ax.text(5.5,1.06,'Phosphoprotein (pP)',transform=ax.get_xaxis_transform(),ha='center',fontweight='bold',fontsize=13)
cax=fig.add_axes([.89,.16,.025,.67]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cm),cax=cax);cb.set_label('Median residual Spearman ρ')
fig.text(.15,.025,'Dot area and number = supported cancer strata (linear-residual q < 0.05).',fontsize=10)
save(fig,'Figure_S2_Residual_Context')
# S3: complete 5440-row atlas, original metric order, 17 canonical pairs.
d=read('S6a_TCGA_Full');anchors=read('S6c_TCGA_Anchors');assert len(d)==5440 and len(anchors)==17
metrics=d.correlated_program_or_gene.drop_duplicates().tolist();assert len(metrics)==68
x=d.groupby(['correlated_program_or_gene','program_label']).spearman_rho.median().unstack().reindex(index=metrics,columns=programs)
anchor=set(zip(anchors.immune_signature_68,anchors.signature_label));assert len(anchor)==17
fig,axs=plt.subplots(1,2,figsize=(15.1,12.3));fig.subplots_adjust(left=.19,right=.91,top=.94,bottom=.12,wspace=.82)
norm=TwoSlopeNorm(vmin=-1,vcenter=0,vmax=1)
for k,ax in enumerate(axs):
 rows=metrics[k*34:(k+1)*34];im=mesh(ax,x.loc[rows].to_numpy(),norm)
 ax.set_title(f'Immune metrics {1+k*34}–{34+k*34}',loc='left',fontsize=14,pad=12)
 ax.set_yticks(range(34),rows,fontsize=9.6);ax.set_xticks(range(8),labs,rotation=50,ha='right',fontsize=10.4)
 ax.text(-.04,1.015,'ab'[k],transform=ax.transAxes,ha='right',va='bottom',fontweight='bold',fontsize=16)
 for j,m in enumerate(rows):
  for i,p in enumerate(programs):
   if (m,p) in anchor:ax.add_patch(Rectangle((i-.47,j-.47),.94,.94,fill=False,edgecolor='black',linewidth=1.45,zorder=5))
cax=fig.add_axes([.94,.12,.018,.82]);cb=fig.colorbar(im,cax=cax,ticks=[-1,-.5,0,.5,1]);cb.set_label('Median within-cancer Spearman ρ')
fig.text(.19,.025,'Black outline: fixed canonical program–anchor link (17 total).',fontsize=11)
save(fig,'Figure_S3_TCGA_Atlas')
# S4: subtype-specific standardized-score medians, C5 descriptive only.
d=read('S6d_TCGA_Subtypes');assert len(d)==48
cols=[f'Immune C{i}' for i in range(1,7)];x=d.pivot(index='signature_label',columns='immune_subtype_short',values='median_score').reindex(index=programs,columns=cols)
ns=d.groupby('immune_subtype_short').n.first();fig,ax=plt.subplots(figsize=(9.5,6));fig.subplots_adjust(left=.17,right=.86,top=.88,bottom=.17)
norm=TwoSlopeNorm(vmin=-2.25,vcenter=0,vmax=2.25);im=mesh(ax,x.to_numpy(),norm);ax.set_title('Median standardized RNA program score',loc='left',fontsize=14,pad=12)
ax.set_xticks(range(6),[f'C{i+1}'+('†' if i==4 else '')+f'\n(n={ns[c]:,})' for i,c in enumerate(cols)]);ax.set_yticks(range(8),labs)
for (j,i),v in np.ndenumerate(x.to_numpy()):ax.text(i,j,f'{v:+.2f}',ha='center',va='center',fontsize=11,color='white' if abs(v)>1.35 else 'black')
cb=fig.colorbar(im,cax=fig.add_axes([.89,.17,.026,.71]),ticks=[-2,-1,0,1,2]);cb.set_label('Median standardized score')
fig.text(.17,.045,'† Immune C5 (n=4): descriptive only.',fontsize=10)
save(fig,'Figure_S4_TCGA_Subtypes')
