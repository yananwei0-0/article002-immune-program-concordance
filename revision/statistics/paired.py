"""Synchronized stratified case bootstrap. Outcomes are ranks, not agreement."""
from settings import *
from adjust import partial, unit
from concurrent.futures import ProcessPoolExecutor

LAYERS=['proteomics','phosphoproteomics']
VARS=['unadjusted','M1_purity','M4_purity_T_myeloid']

def estimate(draw,raw):
    # In each replicate the same sampled case positions apply to every endpoint.
    # Partition by finite-case n for vectorized within-replicate ranking.
    ok=np.isfinite(raw).all(1)[draw]
    counts=ok.sum(1)
    out=np.full((len(draw),len(VARS)),np.nan)
    for n in np.unique(counts):
        if n<6:continue
        rows=counts==n
        chosen=draw[rows][ok[rows]].reshape(-1,n)
        z=unit(stats.rankdata(raw[chosen],axis=1)-(n+1)/2)
        good=np.isfinite(z).all((1,2))
        r=np.where(rows)[0][good]
        z=z[good]
        out[r,0]=(z[:,:,0]*z[:,:,1]).sum(1)
        for j,k in enumerate(VARS[1:],1):
            out[r,j]=partial(z,SPECS[k])
    return out

def cohort(job):
    i,cancer,g,ctx,reg=job
    ctx=ctx.set_index(ID)[CTX].dropna().sort_index()
    n=len(ctx)
    gen=np.random.default_rng([SEED,620,i])
    draw=np.vstack([np.arange(n),gen.integers(n,size=(B,n))])
    result={}
    for prog,v in g.groupby("program_label"):
        scores={}
        for layer,h in v.groupby('comparison_layer'):
            t=h.set_index(ID)[['rna_score','omic_score']].reindex(ctx.index)
            if not testable(*t.dropna().to_numpy().T):continue
            s=t.join(ctx).to_numpy()
            reference=reg.query('program_label==@prog and comparison_layer==@layer').set_index('model')
            a=estimate(draw,s)
            np.testing.assert_allclose(a[0],[reference.rho_same_cases.iloc[0],*(reference.loc[VARS[1:]].rho_adj.tolist())],atol=1e-10,rtol=0.)
            result[(cancer,prog,layer)]=a
            scores[layer]=s
        if len(scores)<2:continue
        keep=np.logical_and.reduce([np.isfinite(s).all(1) for s in scores.values()])
        if not all(testable(*s[keep,:2].T) for s in scores.values()):continue
        pair=[]
        for layer in LAYERS:
            s=scores[layer].copy()
            s[~keep]=np.nan
            pair.append(estimate(draw,s))
        # On the common subset both layers must have the same RNA score.
        np.testing.assert_allclose(scores[LAYERS[0]][keep,0],scores[LAYERS[1]][keep,0],atol=1e-12,rtol=0)
        result[(cancer,prog,'overlap')]=(int(keep.sum()),*pair)
    return result

def report(vec):
    valid=vec[1:][np.isfinite(vec[1:])]
    assert np.isfinite(vec[0]) and len(valid)>=.98*B
    low,high=np.quantile(valid,[.025,.975])
    return dict(estimate=vec[0],low=low,high=high,valid_boot=len(valid))
def main():
    pairs=source('matched_gene_equal_scores')
    info=source('context_features_recomputed')
    ref=pd.read_csv(audit(OUT/'partial_spearman.tsv'),sep='\t')
    ctx=pairs[K].drop_duplicates().merge(info[[ID,*CTX]],how='left',on=ID,validate='1:1')
    assert ctx[CTX].dropna().shape==(1020,4)
    jobs=[(i,c,g,ctx[ctx.cancer==c],ref[ref.cancer==c]) for i,(c,g) in enumerate(pairs.groupby('cancer'))]
    results={}
    with ProcessPoolExecutor(max_workers=5) as pool:
        for x in pool.map(cohort,jobs):
            results.update(x)
    stats_out=[]
    for layer in LAYERS:
        a=np.stack([v for k,v in results.items() if k[2]==layer])
        assert len(a)==(77 if layer==LAYERS[0] else 52)
        med=np.median(a,axis=0)
        for j,s in enumerate(VARS):
            stats_out.append(dict(analysis=layer,quantity='median_rho',model=s,comparisons=len(a),**report(med[:,j])))
            if j:
                stats_out.append(dict(analysis=layer,quantity='median_of_deltas',model=s,comparisons=len(a),
                        **report(np.median(a[:,:,j]-a[:,:,0],axis=0))))
    common=[];prot=[];phospho=[]
    for (c,prog,layer),v in results.items():
        if layer!='overlap':continue
        n,x,y=v
        prot.append(x)
        phospho.append(y)
        for j,s in enumerate(VARS):
            common.append(dict(cancer=c,program_label=prog,n=n,model=s,protein=x[0,j],phospho=y[0,j],**report(x[:,j]-y[:,j])))
    a=np.stack(prot);b=np.stack(phospho)
    for label,z in [('median_protein',a),('median_phospho',b),('median_paired_difference',a-b)]:
        for j,s in enumerate(VARS):
            stats_out.append(dict(analysis='overlap',quantity=label,model=s,comparisons=len(a),**report(np.median(z[:,:,j],axis=0))))
    save(pd.DataFrame(common),'matched_layers')
    f=pd.DataFrame(stats_out);save(f,'synchronized_bootstrap')
    print(f.round(5).to_string(index=False))
    manifest('paired')
if __name__=='__main__':main()
