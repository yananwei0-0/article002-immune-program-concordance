from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
P=Path(__file__).resolve().parent; F=P/'Figures'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelcolor':'black','axes.edgecolor':'black','text.color':'black','xtick.color':'black','ytick.color':'black','axes.linewidth':1,'axes.titleweight':'bold','pdf.fonttype':42,'savefig.facecolor':'white','grid.color':'#D5DFE6','grid.linewidth':.75})
programs=['MHC-I','MHC-II','IFN-gamma','Cytolytic','Checkpoint','Myeloid','TGF/EMT','Proteasome']; labels=[x.replace('gamma','γ') for x in programs]
BLUE='#0B78B4'; ORANGE='#D95F02'; DARKBLUE='#17547F'; layers=['proteomics','phosphoproteomics']
def read(f):return pd.read_csv(P/'Supplementary_Tables'/f'{f}.tsv',sep='\t')
def save(f,name):
 for ext in ['tiff','pdf','png']:
  kw={'dpi':600,'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {'dpi':230} if ext=='png' else {}
  f.savefig(F/f'{name}.{ext}',bbox_inches='tight',pad_inches=.12,**kw)
 plt.close(f)
def style(ax,axis='x'):
 ax.spines[['top','right']].set_visible(False);ax.grid(axis=axis);ax.set_axisbelow(True)
def letter(ax,l):ax.text(-.13,1.035,l,transform=ax.transAxes,fontsize=16,weight='bold')
# Figure 3 a, b from original registries; panel c uses the complete feature-row sensitivity registry.
d=read('primary_correlations');het=read('heterogeneity_sensitivity')
fig=plt.figure(figsize=(10.9,9.6),layout='constrained')
gs=fig.add_gridspec(2,2,width_ratios=[2.25,1],height_ratios=[1.08,1])
ax=fig.add_subplot(gs[0,0]); bx=fig.add_subplot(gs[0,1],sharey=ax)
for j,prog in enumerate(programs):
 for k,(layer,col,mark) in enumerate(zip(layers,[BLUE,ORANGE],['o','s'])):
  t=d[(d.program_label==prog)&(d.comparison_layer==layer)&(d.status=='evaluable')]; y=j+(-.15 if k==0 else .15)
  v=t.spearman_rho.to_numpy()
  if len(v):
   q1,med,q3=np.quantile(v,[.25,.5,.75]);ax.plot([v.min(),v.max()],[y,y],c=col,lw=1.2)
   ax.plot([q1,q3],[y,y],c=col,lw=3.4,solid_capstyle='round')
   for r in t.itertuples():ax.plot(r.spearman_rho,y,marker=mark,mfc=col if r.q_value_bh<.05 else 'white',mec=col,ms=4.8,ls='')
   ax.plot(med,y,marker='D',mfc=col,mec='white',mew=.8,ms=7,ls='')
   hv=het[(het.program_label==prog)&(het.comparison_layer==layer)].descriptive_i2.iloc[0]
   bx.plot(hv,y,marker=mark,color=col,ms=6.5,ls='')
  else: bx.text(.045,y,'NE',ha='left',va='center',fontsize=9)
ax.set_yticks(range(8),labels);ax.set_ylim(7.55,-.55);ax.set_xlim(-.025,1.02);ax.set_xlabel('Cancer-specific Spearman ρ');ax.set_title('Cancer-specific estimates, median and IQR',loc='left',fontsize=12);letter(ax,'a');style(ax)
ax.legend(handles=[Line2D([],[],marker='o',ls='-',c=BLUE,label='RNA–protein'),Line2D([],[],marker='s',ls='-',c=ORANGE,label='RNA–phosphoprotein'),Line2D([],[],marker='o',ls='',mfc='white',mec='black',label='q ≥ 0.05')],frameon=False,loc='upper left',fontsize=9)
bx.tick_params(axis='y',labelleft=False,length=0);bx.set_xlim(-.02,1.02);bx.set_xticks([0,.25,.5,.75,1]);bx.set_xlabel('I² (descriptive)');bx.set_title('Across-cancer heterogeneity',loc='left',fontsize=12);letter(bx,'b');style(bx)
cx=fig.add_subplot(gs[1,:]); t=read('S4a_FeatureSens'); t=t[t.both_evaluable==1]
assert len(t)==129
cx.plot([0,1],[0,1],ls='--',lw=1,color='#505050',zorder=1)
for l,c,m in zip(layers,[BLUE,ORANGE],['o','s']):
 v=t[t.comparison_layer==l];cx.scatter(v.rho_gene_equal,v.rho_feature_row,color=c,marker=m,s=33,edgecolors='white',linewidths=.35,zorder=3)
r=t.loc[t.delta_feature_row_minus_gene_equal.abs().idxmax()]
cx.annotate(f'GBM, TGF/EMT: |Δρ| = {abs(r.delta_feature_row_minus_gene_equal):.3f}',(r.rho_gene_equal,r.rho_feature_row),xytext=(.12,.78),arrowprops={'arrowstyle':'-','color':'black','lw':.9},fontsize=10)
cx.text(.98,.08,'129 jointly evaluable rows\nSame direction: 129/129\nPhosphoprotein median |Δρ| = 0.019',ha='right',va='bottom',transform=cx.transAxes,fontsize=10,bbox={'facecolor':'white','edgecolor':'#CAD2D8','pad':4})
cx.set(xlim=(-.03,1.02),ylim=(-.03,1.02),xlabel='Primary gene-equal Spearman ρ',ylabel='Feature-row sensitivity Spearman ρ');cx.set_title('Scoring sensitivity',loc='left',fontsize=12);letter(cx,'c');style(cx,'both')
save(fig,'Figure_3_Heterogeneity_and_Robustness')
# Figure 4: TCGA anchor medians from the unrounded supplied summary; grouped forest for APOLLO cohorts.
a=read('apollo_sensitivity');reg=a[a.analysis=='original_registry']
fig=plt.figure(figsize=(11.4,8.7),layout='constrained')
gs=fig.add_gridspec(2,2,width_ratios=[.85,1.45],height_ratios=[1.3,1])
ax=fig.add_subplot(gs[0,0])
t=read('S6b_TCGA_Summary').set_index('signature_label').reindex(programs);t=t.rename(columns={'selected_anchor_median_rho':'median_rho'})
for j,v in enumerate(t.median_rho):
 col=BLUE if j<7 else '#202020'
 ax.plot([0,v],[j,j],color=col,lw=1.7);ax.plot(v,j,marker='o',color=col,ms=7)
 ax.text(v-.03,j+.29,f'{v:.3f}',ha='right',va='center',fontsize=9.4,color='black')
ax.set_title('TCGA RNA fixed anchors',loc='left',fontsize=13);letter(ax,'a');ax.set_yticks(range(8),labels);ax.set_ylim(7.57,-.57);ax.set_xlim(0,1.02);ax.set_xticks([0,.25,.5,.75,1]);ax.set_xlabel('Median within-cancer Spearman ρ');style(ax)

bx=fig.add_subplot(gs[0,1]);bx.set_title('APOLLO registered associations',loc='left',fontsize=13);letter(bx,'b')
bx.axvline(0,color='black',ls='--',lw=.9)
groups=[('luad','proteomics',BLUE,'o','LUAD · protein'),('luad','phosphoproteomics',ORANGE,'s','LUAD · phosphoprotein'),('ov','proteomics',DARKBLUE,'^','OV · protein')]
for k,(ca,ly,col,marker,title) in enumerate(groups):
 t=reg[(reg.cancer_code==ca)&(reg.comparison_layer==ly)].set_index('program_label').reindex(programs)
 for j,r in enumerate(t.itertuples()):
  y=j+(k-1)*.24
  if r.status!='evaluable':
   
   if prog_dummy:= (programs[j] in ['Cytolytic','Checkpoint']):
    if k==1:bx.text(-.55,j,'NE (all)',fontsize=9,color='black',ha='left',va='center')
   else:bx.text(-.55,y,'NE',fontsize=8,color=col,ha='left',va='center')
   continue
  v,lo,hi=r.spearman_rho,r.ci_lower,r.ci_upper
  bx.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt=marker,mfc=col if r.q_value_bh<.05 else 'white',mec=col,ecolor=col,ms=6.5,capsize=2.5,lw=1.6)
bx.set_yticks(range(8),labels);bx.set_ylim(7.57,-.57);bx.set_xlim(-.60,1.02);bx.set_xticks([-.5,0,.5,1]);bx.set_xlabel('Spearman ρ (95% CI)');style(bx)
bx.legend(handles=[Line2D([],[],marker=m,color=col,ls='',label=lab) for _,_,col,m,lab in groups]+[Line2D([],[],marker='o',ls='',mfc='white',mec='black',label='q ≥ 0.05')],frameon=False,loc='upper center',bbox_to_anchor=(.51,-.18),ncol=2,fontsize=9.2)
sub=gs[1,:].subgridspec(1,2,width_ratios=[1.6,1],wspace=.03);cx=fig.add_subplot(sub[0]);tx=fig.add_subplot(sub[1],sharey=cx)
rr=a[a.is_ifng_9==1];rows=[rr[(rr.analysis=='scheme_sensitivity')&(rr.scheme=='rc3_fill_zero')].iloc[0]]
for scheme in ['rc3_fill_zero','common_measured_genes']:
 for k in [2,3]:rows.append(rr[(rr.analysis=='coverage_sensitivity')&(rr.scheme==scheme)&(rr.minimum_effective_genes==k)].iloc[0])
names=['Original (n=87)','Fill-zero ≥2 (n=55)','Fill-zero ≥3 (n=20)','Common ≥2 (n=55)','Common ≥3 (n=20)']
cx.set_title('LUAD IFN-γ phosphoprotein sensitivity',loc='left',fontsize=13,pad=11);letter(cx,'c');cx.axvline(0,color='black',ls='--',lw=1)
for i,r in enumerate(rows):
 v,lo,hi=r.spearman_rho,r.ci_lower,r.ci_upper
 cx.errorbar(v,i,xerr=[[v-lo],[hi-v]],fmt='s',mfc=ORANGE if r.q_value_bh<.05 else 'white',mec=ORANGE,ecolor=ORANGE,ms=7,capsize=3,lw=1.8)
 tx.text(.02,i,f'{v:+.3f}  [{lo:+.3f}, {hi:+.3f}]',va='center',fontsize=10.5)
 tx.text(.8,i,f'{r.q_value_bh:.3f}',va='center',fontsize=10.5)
cx.set_xlim(-.84,.22);cx.set_ylim(4.6,-.72);cx.set_yticks(range(5),names);cx.set_xticks([-.8,-.6,-.4,-.2,0,.2]);cx.set_xlabel('Spearman ρ (95% CI)');style(cx)
tx.set_xlim(0,1);tx.axis('off');tx.text(.02,-.53,'Estimate [95% CI]',fontweight='bold');tx.text(.8,-.53,'BH q',fontweight='bold')
save(fig,'Figure_4_TCGA_APOLLO')
# Figure 5a exact count redraw; 5b sample-level contrasts and verified across-sample medians.
d=read('single_cell_contrasts')
fig=plt.figure(figsize=(11.8,9.6),layout='constrained')
gs=fig.add_gridspec(2,3,height_ratios=[1,1.43]);axs=[fig.add_subplot(gs[0,i]) for i in range(3)]
for i,(ax,c,title,denom) in enumerate(zip(axs,['malignant_minus_immune','malignant_minus_stromal','immune_minus_stromal'],['Malignant − immune','Malignant − stromal','Immune − stromal'],[11,11,12])):
 t=d[(d.contrast==c)&(d.paired_donor_n>=6)&(d.q_value_bh<.05)&(d.status=='evaluable')]
 neg=t[t.median_delta<0].groupby('program_label').size().reindex(programs,fill_value=0)
 pos=t[t.median_delta>0].groupby('program_label').size().reindex(programs,fill_value=0)
 assert (neg+pos).sum()==[48,37,44][i]
 yy=np.arange(8);ax.barh(yy,-neg,color=ORANGE,height=.64);ax.barh(yy,pos,color=BLUE,height=.64)
 for j,(n,p) in enumerate(zip(neg,pos)):
  if n:ax.text(-n-.16,j,str(n),ha='right',va='center',fontsize=10)
  if p:ax.text(p+.16,j,str(p),ha='left',va='center',fontsize=10)
 ax.axvline(0,color='black',lw=1);ax.set_title(title+f'\n({denom}/14 evaluable per program)',fontsize=11);ax.set_xlim(-8.2,8.2);ax.set_ylim(7.55,-.55);ax.set_xticks([-6,-3,0,3,6],['6','3','0','3','6']);ax.set_yticks(yy,labels if i==0 else ['']*8);ax.tick_params(axis='y',length=0);style(ax);ax.spines['left'].set_visible(False)
axs[0].text(-.43,1.075,'a',transform=axs[0].transAxes,fontsize=16,weight='bold')
axs[1].set_xlabel('Supported source–cancer rows (negative ← 0 → positive)')
sp=read('S9b_Spatial_Sample_Level_Contrasts'); agg=read('S9_Spatial_BRCA')
samples=['CID4290','CID44971','CID4465','CID4535']; sample_colors=[BLUE,ORANGE,'#6F3DA8','#228833']; marks=['o','s','^','D']
axs2=[fig.add_subplot(gs[1,i]) for i in range(3)]
for k,(ax,c,title) in enumerate(zip(axs2,['malignant_minus_immune','malignant_minus_stromal','immune_minus_stromal'],['Malignant − immune','Malignant − stromal','Immune − stromal'])):
 t=sp[sp.contrast==c];ax.axvline(0,color='black',lw=1,ls='--')
 for j,p in enumerate(programs):
  v=t[t.signature_label==p].set_index('sample_id').reindex(samples).sample_delta
  med=agg[(agg.signature_label==p)&(agg.contrast==c)].median_delta.iloc[0];assert abs(v.median()-med)<1e-12
  for q,(col,m) in enumerate(zip(sample_colors,marks)):
   ax.scatter(v.iloc[q],j+(q-1.5)*.11,color=col,marker=m,s=35,edgecolor='white',linewidth=.35,zorder=3)
  ax.scatter(med,j,facecolor='white',edgecolor='black',marker='D',s=64,linewidth=1.2,zorder=5)
 ax.set_yticks(range(8),labels if k==0 else ['']*8);ax.set_ylim(7.58,-.58);ax.set_xlim(-.8,.8);ax.set_xticks([-.8,-.4,0,.4,.8]);ax.tick_params(axis='y',length=0);ax.set_title(title,fontsize=11);style(ax);ax.spines['left'].set_visible(False)
axs2[0].text(-.43,1.035,'b',transform=axs2[0].transAxes,fontsize=16,weight='bold')
axs2[1].set_xlabel('Sample-level median difference')
axs2[1].legend(handles=[Line2D([],[],marker=m,ls='',color=c,label=s) for s,c,m in zip(samples,sample_colors,marks)]+[Line2D([],[],marker='D',ls='',mfc='white',mec='black',label='Across-sample median')],loc='upper center',bbox_to_anchor=(.5,-.16),ncol=5,frameon=False,fontsize=9)

save(fig,'Figure_5_Compartment_Contrasts')
# S6b exact influence coefficients and S6a one-gene threshold sensitivity from supplied outputs.
d=read('primary_correlations');d=d[d.status=='evaluable'];fig,axs=plt.subplots(1,2,figsize=(11.3,4.7),layout='constrained',gridspec_kw={'width_ratios':[1,1.22]})
ax=axs[0];t=read('S4b_Threshold1');q=t[t.both_evaluable==1];assert len(q)==129
ax.plot([0,1],[0,1],ls='--',color='#505050',lw=1)
for l,c,m in zip(layers,[BLUE,ORANGE],['o','s']):
 v=q[q.comparison_layer==l];ax.scatter(v.rho_min3,v.rho_min1,color=c,marker=m,s=35,edgecolors='white',linewidth=.35)
ax.set(xlim=(-.03,1.02),ylim=(-.03,1.02),xlabel='Primary three-gene threshold ρ',ylabel='One-gene threshold ρ')
ax.text(.04,.96,'Jointly evaluable: 129\nOne-gene threshold: 158/160\n29 additional evaluable rows',ha='left',va='top',transform=ax.transAxes,fontsize=9.5,bbox={'facecolor':'white','edgecolor':'none','pad':3})
ax.set_title('Score-recovery sensitivity',loc='left',fontsize=12);letter(ax,'a');style(ax,'both')
ax=axs[1];maxv=d.max_abs_leave_one_out_rho_delta.max()
for j,p in enumerate(programs):
 for k,(l,c,m) in enumerate(zip(layers,[BLUE,ORANGE],['o','s'])):
  t=d[(d.program_label==p)&(d.comparison_layer==l)]
  ax.plot(t.max_abs_leave_one_out_rho_delta,np.repeat(j+(-.15 if k==0 else .15),len(t)),marker=m,mfc=c,mec=c,ls='',ms=5.3)
ax.axvline(maxv,color='black',ls='--',lw=1);ax.text(maxv-.003,-.45,f'max |Δρ| = {maxv:.3f}',ha='right',va='center',fontsize=10)
ax.set_yticks(range(8),labels);ax.set_ylim(7.6,-.75);ax.set_xlim(-.004,.125);ax.set_xlabel('Maximum |leave-one-case-out Δρ|');ax.set_title('Leave-one-case influence',loc='left',fontsize=12);letter(ax,'b');style(ax);ax.legend(handles=[Line2D([],[],marker='o',ls='',c=BLUE,label='RNA–protein'),Line2D([],[],marker='s',ls='',c=ORANGE,label='RNA–phosphoprotein')],loc='lower right',bbox_to_anchor=(.89,0),frameon=False,fontsize=9)
save(fig,'Figure_S6_Scoring_Influence')
