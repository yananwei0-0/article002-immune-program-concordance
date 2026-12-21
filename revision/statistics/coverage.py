"""Regenerate patient-level gene support from the 30 locked matrices."""
from settings import *
import re, warnings
from collections import defaultdict

def ens(x):
    m=re.search(r'ENSG\d+',str(x))
    return m[0] if m else ''
def nm(x,axis):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        return np.nanmean(x,axis=axis)
def layer_data(item,ids,targets):
    path=audit(item.path,item.sha256)
    import gzip
    with gzip.open(path,'rt') if path.suffix=='.gz' else open(path) as f:
        h=f.readline().strip('\r\n').split('\t')
    if h[0].lower() in ['idx','index','gene','gene_id']: h=h[1:]
    assert set(ids)<=set(h) and len(h)==len(set(h))
    found=[]
    for d in pd.read_csv(path,sep='\t',skiprows=1,header=None,names=['id']+h,
                         usecols=['id']+ids,chunksize=20000,low_memory=False):
        keys=d.id.map(ens)
        part=d.loc[keys.isin(targets),ids].copy()
        if len(part):
            part.index=keys.loc[part.index]
            found.append(part)
    t=pd.concat(found).apply(pd.to_numeric,errors='coerce')
    # Match the original handling: a row with infinite input has no finite SD.
    with np.errstate(invalid='ignore'):
        z=(t.to_numpy()-t.mean(axis=1).to_numpy()[:,None])/t.std(axis=1,ddof=1).replace(0,np.nan).to_numpy()[:,None]
    return t.index,z

def main():
    sig=read(REPO/'tables/supplementary/S1_ProgramGenes.csv')
    targets=set()
    mapping=defaultdict(dict)
    for (prog,gene),g in sig.groupby(['signature','gene_symbol']):
        gene_ids={ens(s) for v in g.ensembl_stable_ids_from_cptac.dropna() for s in v.split(';')}- {''}
        mapping[prog][gene]=gene_ids
        targets.update(gene_ids)
    pairs=source('matched_gene_equal_scores')
    selected=source('selected_sample_map')
    reg=source('primary_concordance_registry')
    rows=[]; arows=[]; outputs=[]; errors=[]
    for cancer,cohort in source('input_files').groupby('cancer'):
        print(cancer,flush=True)
        data={}
        for item in cohort.itertuples():
            ids=selected.query("cancer==@cancer and layer==@item.layer").sample_id.tolist()
            index,z=layer_data(item,ids,targets)
            data[item.layer]=(index,z,{s:i for i,s in enumerate(ids)})
        for (prog,layer),g in pairs[pairs.cancer==cancer].groupby(['program','comparison_layer']):
            meta=dict(cancer=cancer,program=prog,comparison_layer=layer,program_label=g.program_label.iloc[0])
            genes=list(mapping[prog])
            arrays=[]
            for k,labels in [('transcriptomics',g.rna_sample_id),(layer,g.omic_sample_id)]:
                idx,z,order=data[k]
                sub=z[:,[order[s] for s in labels]]
                arrays.append(np.column_stack([nm(sub[idx.isin(mapping[prog][gene])],0) for gene in genes]))
            a,b=arrays
            fa,fb=np.isfinite(a),np.isfinite(b)
            n1,n2=fa.sum(1),fb.sum(1)
            good=(n1>=3)&(n2>=3)
            assert np.array_equal(good,g[['rna_score','omic_score']].notna().all(axis=1))
            assert np.array_equal(n1,g.rna_nonmissing_genes) and np.array_equal(n2,g.omic_nonmissing_genes)
            if good.any():
                for arr,col in [(a,'rna_score'),(b,'omic_score')]:
                    errors.append(abs(nm(arr[good],1)-g[col].to_numpy()[good]).max())
            both=fa&fb
            common=both.sum(1)>=3
            for cid,x,y in zip(g[ID],fa,fb):
                arows.append({**meta,ID:cid,'rna_genes':';'.join(np.array(genes)[x]),
                        'omic_genes':';'.join(np.array(genes)[y]),'shared_genes':';'.join(np.array(genes)[x&y])})
            def sets(f): return len(np.unique(f[good],axis=0))
            rna,omic=g.rna_score.to_numpy(),g.omic_score.to_numpy()
            rec={**meta,'pairs':len(g),'complete':good.sum(),'rna_patterns':sets(fa),'omic_patterns':sets(fb),
                 'different_support_pairs':(good&(fa!=fb).any(axis=1)).sum(),'common_n':common.sum(),
                 'rna_min':n1[good].min() if good.any() else np.nan, 'rna_max':n1[good].max() if good.any() else np.nan,
                 'omic_min':n2[good].min() if good.any() else np.nan,'omic_max':n2[good].max() if good.any() else np.nan}
            for scheme in ['within_pair','fixed_90pct']:
                # The second set is fixed across all patients of a cancer-program-layer.
                mask=both if scheme=='within_pair' else both & (both.mean(axis=0)>=.90)[None,:]
                keep=mask.sum(1)>=3
                if scheme=='fixed_90pct':
                    keep &= mask.sum(1)==mask.any(0).sum()
                xx=nm(np.where(mask,a,np.nan)[keep],1)
                yy=nm(np.where(mask,b,np.nan)[keep],1)
                rho,p=corr(xx,yy)
                before,_=corr(rna[keep],omic[keep])
                outputs.append({**meta,'scheme':scheme,'n':keep.sum(),'eligible_genes':mask.any(0).sum(),
                                'rho_same_cases':before,'rho_shared':rho,'delta':rho-before,'p_approx':p})
            rows.append(rec)
    print('max error',max(errors),flush=True)
    assert max(errors)<1e-10
    for r in reg[reg.eligible_pair_rows==0].itertuples():
        meta={i:getattr(r,i) for i in KEY+['program_label']}
        rows.append({**meta,'pairs':0,'complete':0,'common_n':0})
        outputs.extend([{**meta,'scheme':s,'n':0,'eligible_genes':0} for s in ['within_pair','fixed_90pct']])
    x=reg[KEY+['status','complete_pair_n']].merge(pd.DataFrame(rows),on=KEY,validate='1:1')
    assert len(x)==160 and (x.complete==x.complete_pair_n).all()
    save(x,'gene_support')
    save(pd.DataFrame(arows),'gene_support_by_pair')
    df=pd.DataFrame(outputs)
    df['q']=df.groupby('scheme').p_approx.transform(bh)
    save(df,'shared_gene_sensitivity')
    save(pd.DataFrame([{'max_score_error':max(errors),'matrices':30,'matched_rows':len(pairs)}]),'matrix_check')
    manifest('gene')
if __name__=='__main__':main()
