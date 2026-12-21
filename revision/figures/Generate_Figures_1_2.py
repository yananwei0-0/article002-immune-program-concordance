from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
from PIL import Image,ImageDraw,ImageFont
from docx import Document
from docx.oxml.ns import qn
from io import BytesIO
P=Path(__file__).resolve().parent; F=P/'Figures'; F.mkdir(exist_ok=True)
def read(n): return pd.read_csv(P/'Supplementary_Tables'/f'{n}.tsv',sep='\t')
p=read('primary_correlations'); a=read('partial_spearman'); b=read('synchronized_bootstrap'); t=read('purity_tertiles')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.labelcolor':'#000000','axes.edgecolor':'#000000','text.color':'#000000','xtick.color':'#000000','ytick.color':'#000000','axes.linewidth':0.9,'axes.titlesize':12,'grid.color':'#D6DEE5','grid.linewidth':0.8,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white','axes.titleweight':'bold','pdf.fonttype':42})
programs=['MHC-I','MHC-II','IFN-gamma','Cytolytic','Checkpoint','Myeloid','TGF/EMT','Proteasome']; labs=[x.replace('IFN-gamma','IFN-γ') for x in programs]; cancers=['brca','ccrcc','coad','gbm','hnscc','lscc','luad','ov','pdac','ucec']; layers=['proteomics','phosphoproteomics']; colors=['#0B78B4','#D95F02']; markers=['o','s']
def save(fig,name):
 fig.savefig(F/(name+'.tiff'),dpi=600,pil_kwargs={'compression':'tiff_lzw'},bbox_inches='tight',pad_inches=.12)
 
 for axes in fig.axes:
  for c in axes.collections:c.set_rasterized(False)
 fig.savefig(F/(name+'.pdf'),bbox_inches='tight',pad_inches=.12)
 fig.savefig(F/(name+'.png'),dpi=220,bbox_inches='tight',pad_inches=.12)
 plt.close(fig)
fig, axs=plt.subplots(2,1,figsize=(10.2,9.0)); fig.subplots_adjust(left=.135,right=.865,top=.925,bottom=.115,hspace=.14)
cm=LinearSegmentedColormap.from_list('blue',['#EEF7FA','#72B2CB','#006F94']); cm.set_bad('#E1E5E8')
for i,(ax,l) in enumerate(zip(axs,layers)):
 d=p[p.comparison_layer.eq(l)].pivot(index='program_label',columns='cancer',values='spearman_rho').reindex(index=programs,columns=cancers)
 im=ax.pcolormesh(np.arange(11)-.5,np.arange(9)-.5,d.to_numpy(),vmin=0,vmax=1,cmap=cm,shading='flat',edgecolors='white',linewidth=1.1); ax.set_xlim(-.5,9.5);ax.set_ylim(7.5,-.5)
 ax.set_title(('RNA–protein correlation','RNA–phosphoprotein correlation')[i],loc='left',pad=9); ax.text(-.095,1.033,'ab'[i],transform=ax.transAxes,fontsize=15,weight='bold',ha='left',va='bottom'); [sp.set_visible(False) for sp in ax.spines.values()]
 ax.set_xticks(range(10),[c.upper() for c in cancers]); ax.set_yticks(range(8),labs)
 ax.set_xticks(np.arange(-.5,10,1),minor=True); ax.set_yticks(np.arange(-.5,8,1),minor=True); ax.grid(which='minor',color='white',linewidth=1.4); ax.tick_params(which='both',length=0)
 for j,prog in enumerate(programs):
  for k,ca in enumerate(cancers):
   v=d.iloc[j,k]; row=p[(p.cancer==ca)&(p.program_label==prog)&(p.comparison_layer==l)].iloc[0]
   tx='NE' if pd.isna(v) else f'{v:.2f}'+('†' if row.q_value_bh>=.05 else '')
   ax.text(k,j,tx,ha='center',va='center',color=('#303030' if pd.isna(v) else 'white' if v>=.74 else '#000000'),fontsize=9.5)
 if i==0:ax.tick_params(labelbottom=False)
axs[1].set_xlabel('CPTAC cancer cohort',labelpad=8); cax=fig.add_axes([.885,.115,.024,.81]); cb=fig.colorbar(im,cax=cax,label='Spearman ρ',ticks=[0,.25,.5,.75,1]); cb.ax.set_yticklabels(['0.00','0.25','0.50','0.75','1.00']); fig.text(.135,.038,'Cell text is Spearman ρ. Grey cells were not evaluable (NE); † indicates q ≥ 0.05.',fontsize=9.5)
save(fig,'Figure_1_Primary_Correlations')
# four panels for main composition findings
models=['unadjusted','M1_purity','M4_purity_T_myeloid']; names=['Unadjusted','M1: purity','M4: purity +\nT-cell/myeloid']
fig,axs=plt.subplots(2,2,figsize=(10.6,9.35),layout='constrained',gridspec_kw={'height_ratios':[1.02,1],'width_ratios':[1,1.05]})
ax=axs[0,0]
for i,l in enumerate(layers):
 d=b[(b.analysis==l)&(b.quantity=='median_rho')].set_index('model').loc[models]; x=np.arange(3)+(-.10 if i==0 else .10)
 ax.errorbar(x,d.estimate,yerr=[d.estimate-d.low,d.high-d.estimate],fmt=markers[i]+'-',color=colors[i],capsize=4,lw=1.8,ms=7,label=['RNA–protein (77)','RNA–phosphoprotein (52)'][i])
 for xx,y,lo,hi in zip(x,d.estimate,d.low,d.high): ax.annotate(f'{y:.3f}',(xx,hi if i==0 else lo),xytext=(0,7 if i==0 else -13),textcoords='offset points',ha='center',fontsize=9,color=colors[i],weight='bold')
ax.set_xticks(range(3),names);ax.set_xlim(-.32,2.32);ax.set_ylim(.27,.87);ax.set_ylabel('Median Spearman ρ (95% CI)');ax.set_title('Composition-adjusted correlations',loc='left');ax.legend(loc='lower left',frameon=False,fontsize=9);ax.grid(axis='y',alpha=1)
ax=axs[0,1]
for i,l in enumerate(layers):
 d=a[(a.comparison_layer==l)&(a.model=='M4_purity_T_myeloid')].groupby('program_label')[['rho_same_cases','rho_adj']].median().reindex(programs)
 for j,(pr,r) in enumerate(d.iterrows()):
  yy=j+(-.15 if i==0 else .15)
  if pd.isna(r.rho_adj): ax.text(.10,yy,'NE',fontsize=8,color='#303030',va='center');continue
  ax.plot([r.rho_same_cases,r.rho_adj],[yy,yy],c=colors[i],lw=1.6,alpha=1)
  ax.plot(r.rho_same_cases,yy,marker=markers[i],mfc='white',mec=colors[i],ms=6,ls='none')
  ax.plot(r.rho_adj,yy,marker=markers[i],color=colors[i],ms=6,ls='none')
ax.set_yticks(range(8),labs);ax.invert_yaxis();ax.set_xlim(0,1);ax.set_xlabel('Median Spearman ρ');ax.set_title('Program-level attenuation (M4)',loc='left');ax.grid(axis='x',alpha=1)
ax.legend(handles=[plt.Line2D([],[],marker='o',ls='',mfc='white',mec='black',label='Unadjusted'),plt.Line2D([],[],marker='o',ls='',color='black',label='M4 adjusted')],loc='lower right',frameon=False,fontsize=8)
ax=axs[1,0]
for i,l in enumerate(layers):
 d=t[t.comparison_layer==l].pivot(index=['cancer','program'],columns='tertile_label',values='rho').dropna(); ys=d[['low','middle','high']].median()
 ax.plot(range(3),ys,marker=markers[i],color=colors[i],ms=7,lw=1.8,label=f'{["RNA–protein","RNA–phosphoprotein"][i]} ({len(d)})')
 for x,y in enumerate(ys):ax.annotate(f'{y:.3f}',(x,y),xytext=(0,12 if i==0 else -16),textcoords='offset points',ha='center',color=colors[i],weight='bold',fontsize=9)
ax.set_xticks(range(3),['Low','Middle','High']);ax.set_xlim(-.25,2.25);ax.set(xlabel='Within-cancer purity tertile',ylabel='Median Spearman ρ',ylim=(.35,.82));ax.set_title('Within-purity correlations',loc='left');ax.legend(loc='lower left',frameon=False,fontsize=9);ax.grid(axis='y',alpha=1)
ax=axs[1,1]
d=b[(b.analysis=='overlap')&(b.quantity=='median_paired_difference')].set_index('model').loc[models]
y=np.arange(3)
ax.axvline(0,c='#303030',ls='--',lw=1);ax.errorbar(d.estimate,y,xerr=[d.estimate-d.low,d.high-d.estimate],fmt='D',color='#202830',capsize=4,ms=7,lw=2)
for j,r in enumerate(d.itertuples()):ax.annotate(f'{r.estimate:.3f} [{r.low:.3f}, {r.high:.3f}]',(r.high,j),xytext=(6,0),textcoords='offset points',ha='left',va='center',fontsize=9)
ax.set_yticks(y,names);ax.invert_yaxis();ax.set_xlim(-.015,.36);ax.set_ylim(2.35,-.35);ax.set_xlabel('Median paired Δρ (protein − phosphoprotein)',fontsize=10);ax.set_title('Same-case layer difference (50)',loc='left');ax.grid(axis='x',alpha=1)
for letter,ax in zip('abcd',axs.ravel()):
 ax.text(-.12,1.035,letter,transform=ax.transAxes,ha='left',va='bottom',fontsize=15,fontweight='bold'); ax.set_axisbelow(True)
fig.get_layout_engine().set(w_pad=.15,h_pad=.15,wspace=.10,hspace=.10)
save(fig,'Figure_2_Composition_Adjustment')
