from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from .common import ROOT,VENDOR,run,source_python,tsv
from .genotypes import load_vcf

MODELS={'A':{'m1':'L_to_E','m2':'E_to_L','m3':'independent'},
        'B':{'m1':'E_to_L','m2':'L_to_E','m3':'independent'}}

def combine_branches(a,b):
    """a/b are PCT-passing model labels or None. Missing is never conflict."""
    present=[v for v in (a,b) if v is not None]
    if not present: return 'unassigned'
    if len(present)==1: return present[0]
    return a if a==b else 'conflicting'

def bh(p):
    p=np.asarray(p,float); out=np.full(p.shape,np.nan); ix=np.flatnonzero(np.isfinite(p))
    order=ix[np.argsort(p[ix],kind='stable')]; n=len(order)
    if n: out[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1])
    return out

def run_branches(data,out,trios,config):
    data,out=Path(data),Path(out); records=[]
    G,V,samples,_=load_vcf(data/'genotypes.vcf')
    tsv(pd.DataFrame(G,index=V.snp_id,columns=samples).rename_axis('snp_id').reset_index(),out/'dosages.tsv')
    for branch,kind,other in [('A','lncRNA','protein_coding'),('B','protein_coding','lncRNA')]:
        path=Path(trios[branch]); df=pd.read_csv(path,sep='\t')
        if config.get('benchmark',{}).get('candidate_only_inference',False):
            candidates=pd.read_csv(data/'candidates.tsv',sep='\t')
            allowed=set(zip(candidates.eLncRNA,candidates.eGene))
            keys=zip(df.phe_id_cis,df.phe_id_trans) if branch=='A' else zip(df.phe_id_trans,df.phe_id_cis)
            selected=df.loc[[k in allowed for k in keys]].copy()
            path=out/f'{branch}.candidate_trios.tsv'; tsv(selected,path); df=selected
        if df.empty: continue
        run(['Rscript',ROOT/'scripts/original_bn_wrapper.R',VENDOR,data/'genotypes.vcf',
             data/f'{kind}.adjusted.bed',data/f'{other}.adjusted.bed',path,
             out/f'{branch}.dosages.rds',out/f'{branch}.cis.rds',out/f'{branch}.trans.rds'],out/'inference.log')
        pct=out/f'{branch}.pct.tsv'
        source_python('04_get_trios','calc_correlation_lncRNA_gene_over_SNP.py',
           dict(trios=str(path),vcf=str(data/'genotypes.vcf'),cis_genes=str(data/f'{kind}.normalized.bed'),
                trans_genes=str(data/f'{other}.normalized.bed')),[str(pct)])
        run(['Rscript',ROOT/'scripts/ppcor_audit.R',path,data/'expression_normalized.tsv',out/'dosages.tsv',
             out/f'{branch}.ppcor.tsv'],out/'inference.log')
        run(['Rscript',ROOT/'scripts/mrpc_adapter.R',path,data/'expression_adjusted.tsv',out/'dosages.tsv',
             out/f'{branch}.mrpc.tsv'],out/'inference.log')
        bn=pd.read_csv(str(path)+'.bn.tsv',sep='\t'); cor=pd.read_csv(pct,sep='\t')
        mrpc=pd.read_csv(out/f'{branch}.mrpc.tsv',sep='\t')
        audit=pd.read_csv(out/f'{branch}.ppcor.tsv',sep='\t')
        joined=cor.merge(audit,on=['QTL','cis_gene','trans_gene'],validate='one_to_one')
        delta=np.abs(joined.pv_cis_trans_ctrl_QTL-joined.partial_p)
        tsv(joined.assign(partial_p_abs_difference=delta),out/f'{branch}.pct_backend_comparison.tsv')
        df=bn.merge(cor,on=['QTL','cis_gene','trans_gene'],validate='one_to_one').merge(
            mrpc,on=['QTL','cis_gene','trans_gene'],validate='one_to_one')
        df['branch']=branch
        df['eLncRNA']=df.cis_gene if branch=='A' else df.trans_gene
        df['eGene']=df.trans_gene if branch=='A' else df.cis_gene
        df['bn_model']=df.best.map(MODELS[branch]).fillna('unassigned')
        df['mrpc_model']=df.mrpc_class.map({'cis_to_trans':MODELS[branch]['m1'],
            'trans_to_cis':MODELS[branch]['m2'],'no_transcript_edge':'nonmediated','undirected':'unassigned'})
        records.append(df)
    result=pd.concat(records,ignore_index=True) if records else pd.DataFrame(columns=[
        'eLncRNA','eGene','branch','bn_model','mrpc_model','pv_cis_trans','pv_cis_trans_ctrl_QTL','QTL'])
    if result.duplicated(['eLncRNA','eGene','branch']).any():
        raise ValueError('Multiple lead-SNP trios per branch: inspect source tie handling before proceeding')
    tsv(result,out/'branch_predictions.tsv'); return result

def predict_pairs(data,branches,alpha,out,cis=None):
    """Only measured data, candidate IDs, QTL evidence; ground truth is never loaded."""
    candidates=pd.read_csv(Path(data)/'candidates.tsv',sep='\t')
    expr=pd.read_csv(Path(data)/'expression_adjusted.tsv',sep='\t',index_col=0)
    expr.columns=expr.columns.astype(str)
    p=[spearmanr(expr.loc[r.eLncRNA],expr.loc[r.eGene]).pvalue for r in candidates.itertuples()]
    q=bh(p) # Baseline only; never used for QTL significance.
    table=branches.set_index(['eLncRNA','eGene','branch'])
    discoveries={k:set() for k in ('lncRNA','protein_coding')}
    if cis:
        from .common import read_space
        discoveries={k:{r[0] for r in read_space(path,16)} for k,path in cis.items()}
    rows=[]
    for i,pair in enumerate(candidates.itertuples(index=False)):
        available={}
        for b in ['A','B']:
            key=(pair.eLncRNA,pair.eGene,b)
            if key in table.index: available[b]=table.loc[key]
        passing={b:r for b,r in available.items() if r.pv_cis_trans<alpha and r.pv_cis_trans_ctrl_QTL<alpha}
        def first(mapping,field='bn_model',prefer='A'):
            for b in [prefer,'B' if prefer=='A' else 'A']:
                if b in mapping: return mapping[b][field]
            return 'unassigned'
        common=dict(eLncRNA=pair.eLncRNA,eGene=pair.eGene,branches_constructed=len(available),
            branches_passing_pct=len(passing),association_p=p[i],association_q=q[i],
            qtl_detected_L=pair.eLncRNA in discoveries['lncRNA'],
            qtl_detected_E=pair.eGene in discoveries['protein_coding'],
            branch_A_snp=available['A'].QTL if 'A' in available else '',
            branch_B_snp=available['B'].QTL if 'B' in available else '')
        values={'Association':'associated' if len(available)>0 and q[i]<alpha else 'unassigned',
            'BN':first(available),'BN_PCT':first(passing),
            'Full':combine_branches(*(passing[b].bn_model if b in passing and
                         passing[b].bn_model!='unassigned' else None for b in ['A','B'])),
            'MRPC':first(available,'mrpc_model'),
            'BN_prefer_B':first(available,prefer='B'),'BN_PCT_prefer_B':first(passing,prefer='B')}
        state=('no_branch' if not available else 'one_constructed' if len(available)==1 else
               'two_neither_pct' if not passing else 'two_one_pct' if len(passing)==1 else
               'two_pct_bn_unassigned' if any(r.bn_model=='unassigned' for r in passing.values()) else
               'two_conflicting' if values['Full']=='conflicting' else 'two_consistent')
        for method,pred in values.items():
            eligible=(len(passing)>0 if method in ['BN_PCT','BN_PCT_prefer_B','Full'] else len(available)>0)
            rows.append(dict(**common,method=method,prediction=pred,eligible=eligible,complementary_state=state))
    result=pd.DataFrame(rows); tsv(result,out); return result
