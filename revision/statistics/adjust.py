"""Within-cancer partial Spearman and purity strata. Only aggregate outputs."""
from settings import *
from concurrent.futures import ProcessPoolExecutor

def context(pairs):
    a=source('context_input_files')
    cc=[]
    for r in a.itertuples():
        if r.role not in ['tumor_purity','cibersort']: continue
        g=pd.read_csv(audit(r.path,r.sha256),sep='\t')
        if r.role=='tumor_purity':
            assert g.Sample_ID.str.endswith('-T').all()
            pur=g[['Sample_ID','TumorPurity','ImmuneScore']].copy()
            pur.columns=[ID]+CTX[:2]
            pur[ID]=pur[ID].str[:-2]
        else:
            g=g.loc[g['Input Sample'].str.endswith('-T')].copy()
            g[ID]=g['Input Sample'].str[:-2]
            g['cancer']=Path(r.path).parent.name.split('-')[-1]
            for col,starts in zip(CTX[2:],[('T cells',),('Macrophages','Monocytes','Dendritic cells')]):
                cols=[c for c in g if c.startswith(starts)]
                assert cols
                g[col]=g[cols].apply(pd.to_numeric,errors='coerce').sum(axis=1,min_count=1)
            cc.append(g[K+CTX[2:]])
    cases=pairs[K].drop_duplicates()
    assert not cases[ID].duplicated().any() and len(cases)==1023
    c=cases.merge(pur,how='left',on=ID,validate='1:1').merge(pd.concat(cc),how='left',on=K,validate='1:1')
    old=cases.merge(source('context_features_recomputed'),on=ID,how='left',validate='1:1')
    np.testing.assert_allclose(c[CTX],old[CTX],equal_nan=True,atol=1e-8,rtol=1e-12)
    assert c[CTX].isna().nunique(axis=1).eq(1).all()
    c['tertile']=c.groupby('cancer')[CTX[0]].transform(lambda v:pd.qcut(v,3,labels=False)+1)
    save(c.groupby('cancer').agg(n=(ID,'size'),complete=(CTX[0],'count'),
        min_purity=(CTX[0],'min'),p33=(CTX[0],lambda x:x.quantile(1/3)),
        p67=(CTX[0],lambda x:x.quantile(2/3)),max_purity=(CTX[0],'max')).reset_index(),'composition_coverage')
    return pairs.merge(c,on=K,how='left',validate='m:1')

def unit(x):
    with np.errstate(invalid='ignore',divide='ignore'):
        return x/np.linalg.norm(x,axis=-2,keepdims=True)
def partial(z,idx):
    xy=z[:,:,:2]
    a=z[:,:,np.array(idx)+2]
    gram=a.transpose(0,2,1)@a
    ok=np.linalg.eigvalsh(gram)[:,0]>1e-10
    residuals=xy[ok]-a[ok]@np.linalg.solve(gram[ok],a[ok].transpose(0,2,1)@xy[ok])
    res=unit(residuals)
    r=np.full(len(z),np.nan)
    r[ok]=(res[:,:,0]*res[:,:,1]).sum(1)
    return r
def perm_p(z,idx,rho,rng):
    # Refit both partial regressions after shuffling the response's reduced-model residuals.
    Q=np.linalg.qr(z[:,np.array(idx)+2],mode='reduced')[0]
    resid=unit(z[:,:2]-Q@(Q.T@z[:,:2]))
    hits=0
    for start in range(0,P,500):
        perm=rng.permuted(np.tile(resid[:,1],(min(500,P-start),1)),axis=1)
        y=unit((perm-(perm@Q)@Q.T).T)
        hits+=int((np.abs(resid[:,0]@y)>=abs(rho)-1e-12).sum())
    return (1+hits)/(P+1)
def one(job):
    i,meta,raw=job
    x=raw[['rna_score','omic_score',*CTX]].dropna().to_numpy()
    n=len(x)
    sub=[]; bins=[]
    for j in [1,2,3]:
        t=raw.loc[raw.tertile==j,['rna_score','omic_score']].dropna()
        r,p=corr(*t.to_numpy().T)
        bins.append({**meta,'tertile':j,'n':len(t),'rho':r,'p':p})
    if not testable(x[:,0],x[:,1]):
        return [{**meta,'model':s,'n':n,'status':'not_evaluable'} for s in SPECS],bins
    np.testing.assert_array_equal(np.isfinite(x),True)
    rng=np.random.default_rng([SEED,i])
    indices=np.vstack([np.arange(n),rng.integers(0,n,size=(B,n))])
    z=unit(stats.rankdata(x[indices],axis=1)-(n+1)/2)
    unadj=(z[:,:,0]*z[:,:,1]).sum(1)
    u=unadj[0]
    assert abs(u-stats.spearmanr(x[:,0],x[:,1]).statistic)<1e-12
    for s,idx in SPECS.items():
        adj=partial(z,idx)
        r=adj[0]
        if not np.isfinite(r):
            sub.append({**meta,'model':s,'n':n,'status':'rank_deficient'})
            continue
        # Verify by inverse of the empirical rank correlation matrix.
        C=z[0][:,[0,1,*[k+2 for k in idx]]]
        precision=np.linalg.inv(C.T@C)
        alt=-precision[0,1]/np.sqrt(precision[0,0]*precision[1,1])
        assert abs(r-alt)<1e-9
        df=n-len(idx)-2
        p=stats.t.sf(abs(r)*np.sqrt(df/(1-r*r)),df)*2
        valid=np.isfinite(adj[1:])&np.isfinite(unadj[1:])
        assert valid.sum()>=.99*B
        def ci(v):
            return np.quantile(v[1:][valid],[.025,.975])
        lo,hi=ci(adj); dlo,dhi=ci(adj-unadj); ulo,uhi=ci(unadj)
        pp=perm_p(z[0],idx,r,rng) if s in ('M1_purity','M4_purity_T_myeloid') else np.nan
        sub.append({**meta,'model':s,'n':n,'status':'evaluable','rho_same_cases':u,'before_low':ulo,'before_high':uhi,
          'rho_adj':r,'ci_low':lo,'ci_high':hi,'delta':r-u,'delta_low':dlo,'delta_high':dhi,
          'df':df,'p':p,'permutation_p':pp,'valid_boot':valid.sum(),'max_adjuster_vif':np.diag(np.linalg.inv(C[:,2:].T@C[:,2:])).max(),
          'identity_error':abs(r-alt)})
    return sub,bins

def summarize(df,groups):
    rows=[]
    for key,g in df.groupby(groups):
        pre=dict(zip(groups,key))
        d=g.dropna(subset=['rho_adj'])
        rows.append({**pre,'registered':len(g),'evaluable':len(d),'before':d.rho_same_cases.median(),
            'after':d.rho_adj.median(),'median_delta':d.delta.median(),'positive':(d.rho_adj>0).sum(),
            'positive_q05':((d.rho_adj>0)&(d.q<.05)).sum(),'negative_q05':((d.rho_adj<0)&(d.q<.05)).sum(),
            'positive_joint_q05':((d.rho_adj>0)&(d.q_all_models<.05)).sum(),
            'positive_perm_q05':((d.rho_adj>0)&(d.permutation_q<.05)).sum() if d.permutation_q.notna().any() else np.nan,
            'ci_positive':(d.ci_low>0).sum(),'ci_negative':(d.ci_high<0).sum(),
            'min':d.rho_adj.min(),'max':d.rho_adj.max(),'max_vif':d.max_adjuster_vif.max()})
    return pd.DataFrame(rows)

def main():
    reg=source('primary_concordance_registry')
    pairs=context(source('matched_gene_equal_scores'))
    assert not pairs.duplicated(KEY+[ID]).any()
    groups=dict(list(pairs.groupby(KEY)))
    jobs=[];check=[]
    for i,row in reg.iterrows():
        meta={k:row[k] for k in KEY+['program_label','complete_pair_n','spearman_rho']}
        d=groups.get(tuple(row[KEY]),pairs.iloc[:0])
        t=d[['rna_score','omic_score']].dropna()
        r,_=corr(*t.to_numpy().T)
        assert len(t)==row.complete_pair_n
        assert np.isclose(r,row.spearman_rho,atol=1e-12,rtol=0,equal_nan=True)
        check.append({**meta,'rho_check':r,'abs_delta':abs(r-row.spearman_rho)})
        jobs.append((i,meta,d))
    save(pd.DataFrame(check),'baseline_reproduction')
    manifest('composition')
    adj=[];bins=[]
    with ProcessPoolExecutor(max_workers=5) as pool:
        for j,(a,b) in enumerate(pool.map(one,jobs)):
            adj+=a;bins+=b
            if (j+1)%40==0: print(j+1,flush=True)
    v=pd.DataFrame(adj)
    v['q']=v.groupby('model').p.transform(bh)
    v['q_all_models']=bh(v.p)
    v['permutation_q']=v.groupby('model').permutation_p.transform(bh)
    save(v,'partial_spearman')
    for g,tag in [([], 'overall'),(['cancer'],'cancer'),(['program_label'],'program')]:
        s=summarize(v,['comparison_layer','model']+g)
        save(s,'composition_'+tag)
        if not g: print(s.to_string(index=False))
    z=pd.DataFrame(bins)
    z['q_all_tertiles']=bh(z.p)
    save(z,'purity_tertiles')
    save(brief(z,['comparison_layer','tertile'],['rho']),'purity_tertiles_summary')
if __name__=='__main__':main()
