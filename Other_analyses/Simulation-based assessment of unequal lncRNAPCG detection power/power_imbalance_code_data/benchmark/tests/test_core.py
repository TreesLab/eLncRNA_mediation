import copy
import json
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from scipy.stats import rankdata,t
from bench.common import ROOT,source_python,tsv,sha
from bench.genotypes import load_vcf,hwe_exact
from bench.simulation import generate
from bench.inference import combine_branches,bh,predict_pairs
from bench.scoring import metrics
from bench.qtl import trans_fdr,trans_fdr_adaptive

def test_real_genotypes_and_structural_truth(real_data):
    c,out,truth=real_data; G,V,samples,_=load_vcf(out/'genotypes.vcf')
    original,OV,all_samples,_=load_vcf(ROOT/'example/real_chr22.vcf')
    i={v:k for k,v in enumerate(OV.snp_id)}; j={v:k for k,v in enumerate(all_samples)}
    assert set(np.unique(G))<={0,1,2}
    assert np.array_equal(G,original[[i[v] for v in V.snp_id]][:,[j[v] for v in samples]])
    assert len(samples)==120 and set(truth.scenario)=={f'S{k}' for k in range(8)}
    for row in truth.itertuples():
        assert row.truth_direction==('L_to_E' if row.mediation_L_to_E else 'E_to_L' if row.mediation_E_to_L else 'none')
        assert abs(row.ld_r2-row.ld_target)<=c['simulation']['ld_tolerance']+1e-12
    assert len(pd.read_csv(out/'transcripts.tsv',sep='\t'))==2*len(truth)+120
    for kind in ['lncRNA','protein_coding']:
        bed=pd.read_csv(out/f'{kind}.adjusted.bed',sep='\t')
        assert list(bed.columns[6:])==samples
        assert np.isfinite(bed.iloc[:,6:].to_numpy()).all()
    assert hwe_exact(np.array([0]*25+[1]*50+[2]*25))>.9
    assert hwe_exact(np.array([0]*50+[2]*50))<1e-10

def test_reproducible_same_real_input_seed(real_data,tmp_path):
    c,out,_=real_data; generate(c,tmp_path)
    for file in out.iterdir():
        if file.is_file(): assert sha(file)==sha(tmp_path/file.name),file.name

def test_multicausal_direct_and_mediated_snp_effects(real_data,tmp_path):
    c,_,_=real_data; c=copy.deepcopy(c)
    c['simulation'].update(causal_snps=2,background_transcripts=0)
    truth=generate(c,tmp_path); G,V,_,_=load_vcf(tmp_path/'genotypes.vcf')
    raw=pd.read_csv(tmp_path/'expression_sem.tsv',sep='\t',index_col=0)
    index={v:i for i,v in enumerate(V.snp_id)}
    def genetic(values):
        return sum((r['beta_raw_dosage']*G[index[r['snp_id']]] for r in json.loads(values)),start=np.zeros(G.shape[1]))
    for row in truth.itertuples():
        gL=genetic(row.direct_snp_effects_L); gE=genetic(row.direct_snp_effects_E)
        totalL=gL+row.mediation_E_to_L*gE; totalE=gE+row.mediation_L_to_E*gL
        assert np.isclose(np.var(totalL)/np.var(raw.loc[row.eLncRNA]),row.realized_genetic_variance_ratio_L,atol=1e-12)
        assert np.isclose(np.var(totalE)/np.var(raw.loc[row.eGene]),row.realized_genetic_variance_ratio_E,atol=1e-12)

@pytest.mark.parametrize('a,b,expected',[
    ('L_to_E','L_to_E','L_to_E'),('L_to_E','E_to_L','conflicting'),
    ('L_to_E',None,'L_to_E'),(None,'E_to_L','E_to_L'),(None,None,'unassigned'),
    ('independent','L_to_E','conflicting'),('independent','independent','independent')])
def test_complementary_rules_match_original(a,b,expected,tmp_path):
    assert combine_branches(a,b)==expected
    path=tmp_path/'input.tsv'; dest=tmp_path/'out.tsv'
    tsv(pd.DataFrame([dict(mediation_type_1=a or 'uncertain',mediation_type_2=b or 'uncertain')]),path)
    source_python('04_get_trios','summarize_mediation_types.py',[str(path)],[str(dest)])
    actual=pd.read_csv(dest,sep='\t').mediation_type.iloc[0]
    assert {'uncertain':'unassigned','conflict':'conflicting'}.get(actual,actual)==expected

def test_original_pct_spearman_and_rank_partial(real_data,tmp_path):
    c,data,_=real_data; G,V,samples,_=load_vcf(data/'genotypes.vcf')
    expr=pd.read_csv(data/'expression_normalized.tsv',sep='\t',index_col=0)
    candidates=pd.read_csv(data/'candidates.tsv',sep='\t').head(3)
    rows=[dict(var_id=V.snp_id.iloc[0],phe_id_cis=r.eLncRNA,phe_id_trans=r.eGene) for r in candidates.itertuples()]
    path=tmp_path/'trios.tsv'; pct=tmp_path/'pct.tsv'; tsv(pd.DataFrame(rows),path)
    source_python('04_get_trios','calc_correlation_lncRNA_gene_over_SNP.py',dict(
        trios=str(path),vcf=str(data/'genotypes.vcf'),cis_genes=str(data/'lncRNA.normalized.bed'),
        trans_genes=str(data/'protein_coding.normalized.bed')),[str(pct)])
    actual=pd.read_csv(pct,sep='\t')
    for row in actual.itertuples():
        x=rankdata(expr.loc[row.cis_gene]); y=rankdata(expr.loc[row.trans_gene]); z=rankdata(G[0])
        design=np.column_stack([np.ones(len(z)),z]); xr=x-design@np.linalg.lstsq(design,x,rcond=None)[0]
        yr=y-design@np.linalg.lstsq(design,y,rcond=None)[0]; r=np.corrcoef(xr,yr)[0,1]
        p=2*t.sf(abs(r)*np.sqrt((len(z)-3)/(1-r*r)),len(z)-3)
        assert np.isclose(row.stats_cis_trans_ctrl_QTL,r,atol=1e-10)
        assert np.isclose(row.pv_cis_trans_ctrl_QTL,p,atol=1e-10)
        for alpha in [.05,.01]:
            assert ((row.pv_cis_trans<alpha)&(row.pv_cis_trans_ctrl_QTL<alpha))==((row.pv_cis_trans<alpha)&(p<alpha))

def test_original_lead_and_dual_eligibility(tmp_path):
    cis=tmp_path/'cis'; trans=tmp_path/'trans'; joined=tmp_path/'joined'; lead=tmp_path/'lead'
    # Known format, not simulation inference: causal labels are never supplied.
    cis.write_text('L 22 100 100 + 2 20 v1 22 120 120 0.001 0.2 0.3 0.1 1\n'
                   'L 22 100 100 + 2 30 v2 22 130 130 0.01 0.1 0.2 0.1 0\n')
    trans.write_text('E 22 200 v1 22 120 0.002 0.01 0.4\nE 22 200 v2 22 130 0.003 0.02 0.3\n')
    source_python('04_get_trios','get_trios.py',[str(cis),str(trans)],[str(joined)])
    source_python('04_get_trios','get_top_variant_trios.py',[str(joined)],[str(lead)])
    assert list(pd.read_csv(lead,sep='\t').var_id)==['v1']

def test_trans_rank_fdr_no_bh_and_empty():
    nominal=[.001,.01,.04]; perm=[[.005,.02]]*100
    fdr,passed,_=trans_fdr(nominal,perm,.05)
    assert np.allclose(fdr[:,0],[0,.5,2/3]) and passed==1
    assert trans_fdr([],perm,.05)[1]==0
    assert np.allclose(bh([.01,.04,.03]),[.03,.04,.04])

def test_adaptive_fdr_exact_source_prefix():
    rng=np.random.default_rng(901)
    nominal=np.sort(np.r_[np.full(500,.000001),rng.uniform(.001,.05,6000)])
    perm=[rng.uniform(.0001,.05,6000) for _ in range(100)]
    for alpha in [.05,.01]:
        full,n,rows=trans_fdr(nominal,perm,alpha)
        prefix,an,arows=trans_fdr_adaptive(nominal,perm,alpha)
        assert n==an and np.array_equal(np.asarray(rows),np.asarray(arows))
        assert np.array_equal(full[:len(prefix)],prefix)
        assert len(prefix)<len(full)

def test_metrics_keep_abstentions_and_wrong_directions():
    d=pd.DataFrame(dict(truth_direction=['L_to_E','E_to_L','none','L_to_E'],
        prediction=['L_to_E','L_to_E','L_to_E','unassigned'],method=['Full']*4,
        qtl_detected_L=[True]*4,qtl_detected_E=[False]*4,
        branches_constructed=[1,2,1,0],branches_passing_pct=[1,2,1,0]))
    m=metrics(d)
    assert m['n_candidates']==4 and m['n_directional']==3
    assert m['false_mediation']==m['wrong_direction']==1
    assert np.isclose(m['fdp'],2/3) and m['sensitivity']==.5
    assert np.isclose(m['direction_accuracy'],1/3)
    assert np.isclose(m['directional_sensitivity'],1/3)
    assert m['n_true_E_to_L']==1 and m['sensitivity_E_to_L']==0
    d['prediction']='unassigned'; assert np.isnan(metrics(d)['fdp'])
    d['method']='Association'; d['prediction']='associated'
    assert np.isnan(metrics(d)['direction_accuracy']) and metrics(d)['association_fdp']==.25

def test_prediction_has_no_truth_access(real_data,tmp_path,monkeypatch):
    c,data,truth=real_data; original=pd.read_csv
    def guard(path,*args,**kwargs):
        assert 'ground_truth' not in str(path)
        return original(path,*args,**kwargs)
    monkeypatch.setattr(pd,'read_csv',guard)
    empty=pd.DataFrame(columns=['eLncRNA','eGene','branch'])
    result=predict_pairs(data,empty,.05,tmp_path/'predictions.tsv')
    assert len(result)==len(truth)*7 and set(result.prediction)=={'unassigned'}

def test_all_five_constructed_and_pct_states(real_data,tmp_path):
    _,data,truth=real_data; pairs=truth.head(5); branches=[]
    states=[ [('A','L_to_E',True),('B','L_to_E',True)],
             [('A','L_to_E',True),('B','E_to_L',True)],
             [('A','L_to_E',True)],
             [('A','L_to_E',True),('B','E_to_L',False)],
             [('A','L_to_E',False),('B','E_to_L',False)] ]
    for pair,definition in zip(pairs.itertuples(),states):
        for branch,model,passed in definition:
            branches.append(dict(eLncRNA=pair.eLncRNA,eGene=pair.eGene,branch=branch,
                QTL='test_only_instrument',bn_model=model,mrpc_model='unassigned',
                pv_cis_trans=.001,pv_cis_trans_ctrl_QTL=.001 if passed else .9))
    predictions=predict_pairs(data,pd.DataFrame(branches),.05,tmp_path/'five_states.tsv')
    full=predictions.loc[predictions.method.eq('Full')].head(5)
    assert list(full.prediction)==['L_to_E','conflicting','L_to_E','L_to_E','unassigned']
    assert list(full.complementary_state)==['two_consistent','two_conflicting','one_constructed','two_one_pct','two_neither_pct']

@pytest.mark.skipif(not shutil.which('Rscript'),reason='R unavailable')
def test_mrpc_graph_matrix_orientation():
    import subprocess
    subprocess.run(['Rscript','-e',
        'suppressMessages(library(graph)); g<-new("graphNEL",nodes=c("T","G"),edgemode="directed"); '
        'g<-addEdge("T","G",g); a<-as(g,"matrix"); stopifnot(a["T","G"]==1,a["G","T"]==0)'],check=True)

@pytest.mark.skipif(not shutil.which('plink') or not shutil.which('bcftools'),reason='PLINK/BCFtools unavailable')
def test_real_plink_and_bcf_input_adapters(real_data,tmp_path):
    import subprocess
    from bench.genotypes import normalize_input
    _,data,_=real_data; reference=load_vcf(data/'genotypes.vcf')
    prefix=tmp_path/'plink'
    subprocess.run(['plink','--vcf',str(data/'genotypes.vcf'),'--keep-allele-order','--make-bed','--out',str(prefix)],check=True,capture_output=True)
    for format in ['plink','bcf']:
        output=tmp_path/format; output.mkdir(exist_ok=True)
        if format=='bcf':
            path=tmp_path/'input.bcf'
            subprocess.run(['bcftools','view','-Ob','-o',str(path),str(data/'genotypes.vcf')],check=True)
        else: path=prefix
        converted=normalize_input(dict(format=format,path=str(path)),output)
        actual=load_vcf(converted)
        assert np.array_equal(reference[0],actual[0]) and reference[2]==actual[2]
        pd.testing.assert_frame_equal(reference[1],actual[1])
    assert (tmp_path/'plink/original_input.fam').exists()

@pytest.mark.skipif(not shutil.which('Rscript') or not shutil.which('QTLtools'),reason='BLOCKED: Linux QTLtools/R environment unavailable')
def test_real_end_to_end_original_qtl_bn_pct_mrpc(tmp_path):
    from bench.cli import execute,load
    c=load(ROOT/'config.yaml'); c['genotypes']['path']=str(ROOT/'example/real_chr22.vcf')
    c['thresholds']=[{'qtl':.05,'pct':.05}]
    c['qtl']['trans_workers']=4
    c['simulation'].update(pairs_per_case=1,background_transcripts=200,max_snps=600)
    result=execute(c,tmp_path)
    assert not result.empty
    assert (tmp_path/'qtl_0.05/branch_predictions.tsv').exists()
    assert {'BN','BN_PCT','Full','Association','MRPC'}<=set(result.method)
    # A zero-trio run is not sufficient to validate the BN or PCT integration.
    branches=pd.read_csv(tmp_path/'qtl_0.05/branch_predictions.tsv',sep='\t')
    assert len(branches)>0 and branches.best.notna().any()
    # Filtering only after full QTL discovery must leave each candidate's original
    # BGe scores, PCT and MRPC output exactly unchanged.
    from bench.inference import run_branches
    selected_out=tmp_path/'candidate_filter_parity'; selected_out.mkdir()
    c['benchmark']['candidate_only_inference']=True
    selected=run_branches(tmp_path/'data',selected_out,
        {b:tmp_path/f'qtl_0.05/{b}.trios.tsv' for b in ['A','B']},c)
    # Compare persisted outputs using the same documented 15-digit TSV serialization.
    selected=pd.read_csv(selected_out/'branch_predictions.tsv',sep='\t')
    candidates=pd.read_csv(tmp_path/'data/candidates.tsv',sep='\t')
    allowed=set(zip(candidates.eLncRNA,candidates.eGene))
    expected=branches.loc[[k in allowed for k in zip(branches.eLncRNA,branches.eGene)]]
    keys=['eLncRNA','eGene','branch']
    pd.testing.assert_frame_equal(expected.sort_values(keys).reset_index(drop=True),
        selected.sort_values(keys).reset_index(drop=True),check_exact=True)
