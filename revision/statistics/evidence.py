"""Case linkage and heterogeneity weights from prepared CPTAC results."""
from settings import *
import argparse

def matched(rc):
    d=source("matched_gene_equal_scores")
    reg=source("primary_concordance_registry")
    prov=read(rc/'CPTAC_CASE_PROVENANCE_RC4.csv').rename(columns={'case_id':ID})
    sel=source("duplicate_priority_audit")
    assert not sel.duplicated(K+['layer','sample_id']).any()
    tab=sel[sel.selected==1].pivot(index=K,columns='layer',values='sample_id')
    cnt=sel.groupby(K+['layer']).size().unstack()
    assert not sel.candidate_count.ne(1).any()
    cases=d[K].drop_duplicates().merge(prov,on=K,validate='1:1').set_index(K)
    assert len(cases)==1023 and cases.pdc_tumor_yes.all() and cases.analytic_case.all()
    assert set(prov.set_index(K).query('analytic_case').index)==set(cases.index)
    ids=tab.loc[cases.index]
    for layer,g in d.groupby('comparison_layer'):
        ids2=g.set_index(K)
        assert np.array_equal(ids.loc[ids2.index,'transcriptomics'].values,ids2.rna_sample_id.values)
        assert np.array_equal(ids.loc[ids2.index,layer].values,ids2.omic_sample_id.values)
    for layer,field in [('transcriptomics','rna_sample_id'),('proteomics','proteomics_sample_id'),('phosphoproteomics','phosphoproteomics_sample_id')]:
        assert cases[field].eq(ids[layer]).all()
    caseid=ids.index.get_level_values(ID).to_numpy()
    exact=(ids.transcriptomics==caseid)&(ids.proteomics==caseid)&(ids.phosphoproteomics==caseid)
    no_other_edits=((ids.transcriptomics==caseid)|(ids.transcriptomics==caseid+'_T'))&(ids.proteomics==caseid)&(ids.phosphoproteomics==caseid)
    ok=no_other_edits & cnt.loc[cases.index].eq(1).all(axis=1) & cases.pdc_tumor_yes
    assert ok.all()
    schemes=pd.DataFrame(dict(strict_unique_PDC=ok,also_historical=ok&cases.historical_linkedomics_tumor_list,exact_literal=ok&exact,explicit_T_only=ok&~exact))
    save(schemes.groupby(level=0).sum().reset_index(),'matching_counts')
    save(prov[prov.rna_selected].groupby(['identity_evidence_class','analytic_case']).size().rename('n').reset_index(),'matching_provenance')
    raw=d.merge(schemes.reset_index(),on=K,validate='m:1')
    pairs=dict(list(raw.groupby(KEY)))
    out=[]
    for r in reg.itertuples():
        g=pairs.get(tuple(getattr(r,i) for i in KEY),raw.iloc[:0])
        for s in schemes:
            z=g[g[s]][['rna_score','omic_score']].dropna()
            rho,p=corr(*z.to_numpy().T)
            out.append({**{k:getattr(r,k) for k in KEY+['program_label']},'rule':s,
                        'old_n':r.complete_pair_n,'n':len(z),'old_rho':r.spearman_rho,'rho':rho,'delta':rho-r.spearman_rho,'p_approx':p})
    x=pd.DataFrame(out)
    x['q']=x.groupby('rule').p_approx.transform(bh)
    save(x,'matching_sensitivity')
    s=x.query("rule=='strict_unique_PDC'")
    assert s.n.eq(s.old_n).all() and s.delta.abs().max()<1e-12
    ref=read(rc/'CPTAC_STANDARDIZATION_COMPARISON_RC4.csv')
    assert len(ref)==480
    save(ref.groupby('standardization_scheme').agg(registered=('cancer','size'),evaluable=('rho_delta','count'),
        max_abs_delta=('abs_rho_delta','max'),direction_changed=('direction_changed','sum'),fdr_changed=('fdr_significance_changed','sum'),
        status_changed=('status_changed','sum')).reset_index(),'rna_standardization_prior')
    return reg,d

def het(reg,pairs):
    ref=source('heterogeneity_summary')
    est=[]
    for i,(key,g) in enumerate(pairs.groupby(KEY)):
        d=g[['rna_score','omic_score']].dropna().to_numpy()
        if not testable(*d.T):continue
        n=len(d)
        rng=np.random.default_rng([SEED,913,i])
        ranks=stats.rankdata(d[rng.integers(n,size=(B,n))],axis=1)-(n+1)/2
        ranks=ranks/np.linalg.norm(ranks,axis=1,keepdims=True)
        rb=(ranks[:,:,0]*ranks[:,:,1]).sum(axis=1)
        assert np.isfinite(rb).all()
        vb=np.var(np.arctanh(np.clip(rb,-.999999,.999999)),ddof=1)
        est.append({**dict(zip(KEY,key)),'z_boot_variance':vb,'boot_weights':1/vb,'n_minus3':n-3,
                    'clip_n':int((np.abs(rb)>.999999).sum())})
    x=reg[reg.status=='evaluable'].merge(pd.DataFrame(est),on=KEY,validate='1:1')
    assert len(x)==129
    save(x[KEY+['n_minus3','z_boot_variance','boot_weights','clip_n']],'heterogeneity_weights')
    out=[]
    for key,g in x.groupby(['comparison_layer','program_label']):
        d=dict(zip(['comparison_layer','program_label'],key));d['k']=len(g)
        for w in ['n_minus3','boot_weights']:
            z=np.arctanh(g.spearman_rho)
            Q=(g[w]*(z-np.average(z,weights=g[w]))**2).sum()
            d['I2_'+w]=max(0,1-(len(g)-1)/Q) if Q else 0
        out.append(d)
    y=ref.merge(pd.DataFrame(out),on=['comparison_layer','program_label'],validate='1:1')
    assert len(y)==14 and (y.descriptive_i2-y.I2_n_minus3).abs().max()<1e-10
    save(y,'heterogeneity_reweighted')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--standardization-dir',type=Path,help="Output of audit_cptac_standardization_rc4.py. Required for linkage sensitivity only.")
    args=parser.parse_args()
    if args.standardization_dir:
        reg,d=matched(args.standardization_dir)
    else:
        reg,d=source('primary_concordance_registry'),source('matched_gene_equal_scores')
    het(reg,d)
    manifest('evidence')
