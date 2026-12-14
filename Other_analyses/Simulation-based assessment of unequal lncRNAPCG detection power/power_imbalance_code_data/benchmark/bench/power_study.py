"""Paired, prespecified measurement-reliability study for Reviewer 2 Point 4 part 2."""
import argparse
import copy
import json
import shutil
import time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import numpy as np
import pandas as pd
from .common import ROOT,read_space,sha,tsv
from .cli import execute,load,preflight

CONDITIONS={'equal_reliability':(.9,.9),'lncRNA_lower_reliability':(.5,.9),
            'PCG_lower_reliability':(.9,.5)}

def configuration(rep,condition,background=2000):
    c=load(ROOT/'config.yaml')
    c['purpose']='paired_measurement_reliability_study_part2'
    c['setting_id']=condition
    c['genotypes'].update(path='/reference/reference.GRCh38.vcf.gz',
        annotation_path='/reference/reference.snps.tsv')
    c['simulation'].update(id=f'n350_rep{rep}',repetition=rep,seed=2026111201+100003*rep+350,
        sample_size=350,max_snps=2400,causal_snps=1,pairs_per_case=10,
        background_transcripts=background,background_lncRNA_fraction=.25,
        background_causal_fraction=.5,background_h2_range=[.02,.3],genotype_pcs=5,
        h2_L=.25,h2_E=.25,mediation=.6,residual_variance=1.,
        cases=[dict(name='forward',scenario='S1'),dict(name='reverse',scenario='S2'),
               dict(name='shared_G_no_mediation',scenario='S3')])
    a,b=CONDITIONS[condition]
    c['measurement']=dict(reliability=dict(lncRNA=a,protein_coding=b),
        scope='all_candidate_and_background_transcripts',
        error_model='independent Gaussian observation error after the completed SEM',
        common_error_draws_across_conditions=True)
    c['qtl'].update(adaptive_fdr_prefix=True,fdr_matrix_format='npy_gz',trans_workers=2)
    c['thresholds']=[dict(qtl=.05,pct=.05)]
    c['benchmark'].update(workers=1,candidate_only_inference=True)
    return c

def collect(out,rep,condition,background):
    out=Path(out); data=out/'data'; q=out/'qtl_0.05'; p=q/'pct_0.05'
    truth=pd.read_csv(data/'ground_truth.tsv',sep='\t')
    pred=pd.read_csv(p/'predictions_with_truth_FOR_SCORING_ONLY.tsv',sep='\t')
    found={kind:{r[0] for r in read_space(q/f'{kind}.cis.significant.txt',16)}
           for kind in ['lncRNA','protein_coding']}
    calibration=[]; impacts=[]
    meta=dict(repetition=rep,condition=condition,background_transcripts=background,sample_size=350)
    for case,part in truth.groupby('case'):
        for kind,column in [('lncRNA','eLncRNA'),('protein_coding','eGene')]:
            # Includes genetically transmitted downstream effects, not just direct effects.
            detected=part[column].isin(found[kind])
            calibration.append(dict(**meta,population='candidate',case=case,kind=kind,
                n_tested=len(part),n_genetically_affected=len(part),n_null=0,
                true_qtl_detected=int(detected.sum()),null_qtl_detected=0,
                qtl_detection_rate=float(detected.mean()),null_detection_rate=np.nan))
    bg=pd.read_csv(data/'background_ground_truth.tsv',sep='\t')
    for kind,part in bg.groupby('kind'):
        affected=part.genetic_effect_present.astype(bool); detected=part.gene_id.isin(found[kind])
        calibration.append(dict(**meta,population='background',case='background',kind=kind,
            n_tested=len(part),n_genetically_affected=int(affected.sum()),n_null=int((~affected).sum()),
            true_qtl_detected=int((affected&detected).sum()),null_qtl_detected=int((~affected&detected).sum()),
            qtl_detection_rate=float(detected[affected].mean()),null_detection_rate=float(detected[~affected].mean())))
    for (case,method),part in pred.groupby(['case','method']):
        true=part.truth_direction; call=part.prediction
        causal=true.isin(['L_to_E','E_to_L']); directed=call.isin(['L_to_E','E_to_L'])
        correct=directed&call.eq(true); wrong=directed&causal&call.ne(true)
        false=directed&~causal
        A=part.branch_A_snp.notna()&part.branch_A_snp.astype(str).ne('')
        B=part.branch_B_snp.notna()&part.branch_B_snp.astype(str).ne('')
        denom=int(directed.sum()); n=len(part)
        impacts.append(dict(**meta,case=case,method=method,n_candidates=n,
            true_causal=int(causal.sum()),directional_calls=denom,correct_direction=int(correct.sum()),
            wrong_direction=int(wrong.sum()),false_mediation=int(false.sum()),
            fraction_branch_A=float(A.mean()),fraction_branch_B=float(B.mean()),
            fraction_two_constructed=float((A&B).mean()),fraction_one_constructed=float((A^B).mean()),
            fraction_no_branch=float((~A&~B).mean()),
            fraction_two_pct_consistent=float(part.complementary_state.eq('two_consistent').mean()),
            fraction_two_pct_conflicting=float(part.complementary_state.eq('two_conflicting').mean()),
            fraction_two_one_pct=float(part.complementary_state.eq('two_one_pct').mean()),
            fraction_two_neither_pct=float(part.complementary_state.eq('two_neither_pct').mean()),
            sensitivity_correct_direction=float(correct.sum()/causal.sum()) if causal.any() else np.nan,
            wrong_direction_rate=float(wrong.sum()/causal.sum()) if causal.any() else np.nan,
            false_mediation_rate=float(false.mean()),
            directional_coverage=float(directed.mean()),
            direction_accuracy=float(correct.sum()/denom) if denom else np.nan,
            directional_fdp=float((wrong|false).sum()/denom) if denom else np.nan,
            fraction_unassigned=float(call.eq('unassigned').mean()),fraction_conflicting=float(call.eq('conflicting').mean())))
    audit=pd.read_csv(data/'measurement_audit.tsv',sep='\t')
    aud= audit.groupby(['kind','target_reliability'],as_index=False).agg(
        n_transcripts=('pid','size'),mean_realized_reliability=('realized_variance_component_reliability','mean'),
        mean_latent_variance=('latent_variance','mean'),mean_error_variance=('realized_error_variance','mean'))
    for k,v in meta.items(): aud[k]=v
    return pd.DataFrame(calibration),pd.DataFrame(impacts),aud

def one(root,rep,background):
    root=Path(root); start=time.time(); results=[]; latent_hashes={}
    for condition in CONDITIONS:
        if shutil.disk_usage(root).free<10*1024**3:
            raise RuntimeError('Less than 10 GiB free; raw results preserved, resume after freeing space')
        c=configuration(rep,condition,background)
        path=root/'runs'/f'rep{rep:03d}'/condition
        execute(c,path)
        hashes={n:sha(path/'data'/n) for n in ['genotypes.vcf','expression_sem.tsv',
            'ground_truth.tsv','covariates.tsv','candidates.tsv','background_ground_truth.tsv']}
        if not latent_hashes: latent_hashes=hashes
        elif hashes!=latent_hashes:
            raise RuntimeError(f'Paired latent inputs changed in {rep}/{condition}')
        results.append(collect(path,rep,condition,background))
    pair=dict(repetition=rep,background_transcripts=background,conditions=list(CONDITIONS),
              paired_latent_sha256=latent_hashes,all_paired_inputs_identical=True,seconds=time.time()-start)
    (root/'runs'/f'rep{rep:03d}'/'PAIRING_VERIFIED.json').write_text(json.dumps(pair,indent=2))
    print(json.dumps(dict(event='paired_repetition_completed',**pair)),flush=True)
    return tuple(pd.concat([r[i] for r in results],ignore_index=True) for i in range(3))

def summarize_repetitions(df,groups,metrics):
    rows=[]; rng=np.random.default_rng(20261112)
    for key,part in df.groupby(groups,dropna=False,sort=True):
        if not isinstance(key,tuple): key=(key,)
        for metric in metrics:
            x=part[metric].dropna().to_numpy(float); n=len(x)
            if n>=2:
                boot=rng.choice(x,size=(4000,n),replace=True).mean(axis=1)
                lo,hi=np.quantile(boot,[.025,.975]); mcse=x.std(ddof=1)/np.sqrt(n)
            else: lo=hi=mcse=np.nan
            rows.append(dict(zip(groups,key),metric=metric,mean=float(x.mean()) if n else np.nan,
                lower=lo,upper=hi,monte_carlo_se=mcse,n_valid_repetitions=n,n_total_repetitions=len(part)))
    return pd.DataFrame(rows)

def finalize(root,results):
    root=Path(root); root.mkdir(parents=True,exist_ok=True)
    cal,imp,audit=[pd.concat([r[i] for r in results],ignore_index=True) for i in range(3)]
    for name,df in [('power_calibration_replicates',cal),('power_impact_replicates',imp),('measurement_audit_replicates',audit)]:
        tsv(df.sort_values(['repetition','condition']),root/f'{name}.tsv')
    cs=summarize_repetitions(cal,['background_transcripts','population','case','kind','condition'],
        ['qtl_detection_rate','null_detection_rate'])
    im=[n for n in imp.select_dtypes(include='number').columns if n.startswith('fraction_') or n in
        ['sensitivity_correct_direction','wrong_direction_rate','false_mediation_rate','directional_coverage','direction_accuracy','directional_fdp']]
    ins=summarize_repetitions(imp,['background_transcripts','case','method','condition'],im)
    tsv(cs,root/'power_calibration.tsv'); tsv(ins,root/'power_impact.tsv')
    # Within-repetition differences use the same sampled individuals and latent biology.
    diffs=[]
    for case_method,part in imp.groupby(['background_transcripts','case','method']):
        base=part.loc[part.condition.eq('equal_reliability')].set_index('repetition')
        for condition in list(CONDITIONS)[1:]:
            other=part.loc[part.condition.eq(condition)].set_index('repetition')
            for rep in base.index.intersection(other.index):
                row=dict(background_transcripts=case_method[0],case=case_method[1],method=case_method[2],
                    condition=condition,repetition=rep)
                row.update({m:other.loc[rep,m]-base.loc[rep,m] for m in im})
                diffs.append(row)
    ds=pd.DataFrame(diffs); tsv(ds,root/'paired_differences_replicates.tsv')
    tsv(summarize_repetitions(ds,['background_transcripts','case','method','condition'],im),root/'paired_differences.tsv')
    return cal,imp,audit

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',required=True); parser.add_argument('--repetitions',type=int,required=True)
    parser.add_argument('--workers',type=int,default=8); parser.add_argument('--background',type=int,default=2000)
    parser.add_argument('--purpose',choices=['calibration','primary','background_sensitivity'],required=True)
    args=parser.parse_args(); root=Path(args.out); root.mkdir(parents=True,exist_ok=True)
    if not preflight(root/'validation'): raise RuntimeError('Original tool environment not available')
    plan=dict(purpose=args.purpose,repetitions=args.repetitions,workers=args.workers,
        conditions=CONDITIONS,configuration=configuration(1,'equal_reliability',args.background),
        original_permutations=dict(cis=1000,trans=100),genotype_sha256=sha('/reference/reference.GRCh38.vcf.gz'),
        design='paired measurement reliability; not an expression-matched empirical analysis or complete part-3 benchmark',
        ci_unit='independent biological simulation repetitions; paired contrasts resample paired repetitions',
        no_result_based_stopping=True)
    frozen=root/'STUDY_PLAN.json'
    if frozen.exists() and json.loads(frozen.read_text())!=json.loads(json.dumps(plan)):
        raise RuntimeError('Study parameters differ from the existing frozen plan; choose a new output directory')
    frozen.write_text(json.dumps(plan,indent=2))
    results=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(one,root,rep,args.background):rep for rep in range(1,args.repetitions+1)}
        for future in as_completed(futures):
            results.append(future.result())
            pd.DataFrame(dict(completed_repetitions=[len(results)],planned_repetitions=[args.repetitions])).to_csv(root/'progress.tsv',sep='\t',index=False)
    finalize(root,results)
    (root/'RUN_COMPLETED.json').write_text(json.dumps(dict(purpose=args.purpose,
        completed_repetitions=len(results),conditions=len(CONDITIONS),completed_datasets=len(results)*len(CONDITIONS)),indent=2))

if __name__=='__main__': main()
