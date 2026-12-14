"""Frozen, focused five-method benchmark for Reviewer 2, Point 4."""
from pathlib import Path
import copy,json
import numpy as np
import pandas as pd
from .common import ROOT,tsv,sha
from .cli import load

METHODS=['Association','BN','BN_PCT','Full','MRPC']
REPETITIONS=100
BOOTSTRAPS=4000
CASES=[dict(name='independent_null',scenario='S0',group='Independent null'),
    dict(name='LD_low_forward',scenario='S1',ld_r2=.1,group='Low LD'),
    dict(name='LD_low_reverse',scenario='S2',ld_r2=.1,group='Low LD'),
    dict(name='LD_low_nonmediated',scenario='S4',ld_r2=.1,group='Low LD'),
    dict(name='LD_high_forward',scenario='S1',ld_r2=.9,group='High LD'),
    dict(name='LD_high_reverse',scenario='S2',ld_r2=.9,group='High LD'),
    dict(name='LD_high_nonmediated',scenario='S4',ld_r2=.9,group='High LD'),
    dict(name='pleiotropy_forward',scenario='S5',direction='L_to_E',direct=.3,group='Pleiotropy'),
    dict(name='pleiotropy_reverse',scenario='S5',direction='E_to_L',direct=.3,group='Pleiotropy'),
    dict(name='pleiotropy_nonmediated',scenario='S3',direct_E=.5,group='Pleiotropy'),
    dict(name='confounded_forward',scenario='S6',topology='forward',confounding=.5,group='Confounding'),
    dict(name='confounded_reverse',scenario='S6',topology='reverse',confounding=.5,group='Confounding'),
    dict(name='confounded_nonmediated',scenario='S6',topology='noncausal',genetic_targets='both',confounding=.5,group='Confounding')]
CASE_GROUP={c['name']:c['group'] for c in CASES}

def configuration(rep):
    c=load(ROOT/'config.yaml');c.pop('measurement',None)
    c['purpose']='reviewer2_point4_focused_five_method_benchmark'
    c['setting_id']='n350_original_thresholds'
    c['genotypes'].update(path='/reference/reference.GRCh38.vcf.gz',annotation_path='/reference/reference.snps.tsv')
    c['simulation'].update(id=f'n350_rep{rep:03d}',repetition=rep,seed=2026111301+rep*100003+350,
        sample_size=350,max_snps=2400,causal_snps=1,pairs_per_case=10,background_transcripts=2000,
        background_lncRNA_fraction=.25,background_causal_fraction=.5,background_h2_range=[.02,.3],
        measured_covariates=2,genotype_pcs=5,h2_L=.25,h2_E=.25,mediation=.6,
        residual_variance=1.,ld_r2=.5,ld_tolerance=.1,
        cases=[{k:v for k,v in case.items() if k!='group'} for case in CASES])
    c['qtl'].update(cis_permutations=1000,trans_permutations=100,trans_workers=2,
        adaptive_fdr_prefix=True,fdr_matrix_format='npy_gz')
    c['thresholds']=[dict(qtl=.05,pct=.05)]
    c['benchmark'].update(workers=1,candidate_only_inference=True)
    return c

def prepare_predictions(predictions):
    """Uses observed-data outputs only; association is tested over all candidate pairs."""
    p=predictions.loc[predictions.method.isin(METHODS)].copy()
    a=p.method.eq('Association')
    p.loc[a,'prediction']=np.where(p.loc[a,'association_q'].lt(.05),'associated','unassigned')
    p.loc[a,'eligible']=True
    assert not p.duplicated(['eLncRNA','eGene','method']).any()
    return p

def count_outcomes(part):
    method=part.method.iloc[0];is_association=method=='Association'
    truth=part.truth_direction;pred=part.prediction
    causal=truth.isin(['L_to_E','E_to_L']);null=~causal
    directed=pred.isin(['L_to_E','E_to_L'])
    calls=pred.eq('associated') if is_association else directed
    correct=directed&pred.eq(truth);wrong=directed&causal&pred.ne(truth)
    false=calls&null
    row=dict(n_candidates=len(part),n_true_mediated=int(causal.sum()),n_true_nonmediated=int(null.sum()),
        n_calls=int(calls.sum()),n_calls_on_true_mediated=int((calls&causal).sum()),n_noncausal_calls=int(false.sum()),
        n_correct_direction=None if is_association else int(correct.sum()),
        n_wrong_direction=None if is_association else int(wrong.sum()),
        n_directed_true_mediated=None if is_association else int((directed&causal).sum()),
        n_unassigned=int(pred.eq('unassigned').sum()),n_conflicting=int(pred.eq('conflicting').sum()),
        n_nonmediated_predictions=int(pred.isin(['independent','nonmediated']).sum()),
        n_statistical_association_false=int((calls&part['case'].eq('independent_null')).sum()) if is_association else None)
    return row

def add_rates(row,method):
    row=dict(row);assoc=method=='Association'
    def ratio(a,b):return float(a)/b if b else np.nan
    row['call_rate']=ratio(row['n_calls'],row['n_candidates'])
    row['edge_sensitivity']=ratio(row['n_calls_on_true_mediated'],row['n_true_mediated'])
    # These FDR estimators include no-discovery replicates with FDP=0 (R∨1).
    row['edge_fdp']=row['n_noncausal_calls']/max(row['n_calls'],1)
    row['noncausal_call_rate']=ratio(row['n_noncausal_calls'],row['n_true_nonmediated'])
    row['correct_direction_sensitivity']=np.nan if assoc else ratio(row['n_correct_direction'],row['n_true_mediated'])
    row['orientation_accuracy']=np.nan if assoc else ratio(row['n_correct_direction'],row['n_directed_true_mediated'])
    row['directional_precision']=np.nan if assoc else ratio(row['n_correct_direction'],row['n_calls'])
    row['directional_fdp']=np.nan if assoc else (row['n_wrong_direction']+row['n_noncausal_calls'])/max(row['n_calls'],1)
    row['wrong_direction_rate']=np.nan if assoc else ratio(row['n_wrong_direction'],row['n_true_mediated'])
    row['statistical_association_fdp']=row['n_statistical_association_false']/max(row['n_calls'],1) if assoc else np.nan
    return row

def collect(dataset,rep):
    dataset=Path(dataset);q=dataset/'qtl_0.05';output=q/'pct_0.05'
    # Calls are fixed before loading structural truth.
    prepared=prepare_predictions(pd.read_csv(output/'predictions.tsv',sep='\t'))
    assert len(prepared)==130*5
    tsv(prepared,output/'five_method_predictions.tsv')
    truth=pd.read_csv(dataset/'data/ground_truth.tsv',sep='\t')
    joined=prepared.merge(truth,on=['eLncRNA','eGene'],validate='many_to_one')
    assert len(joined)==len(prepared) and len(truth)==130
    tsv(joined,output/'five_method_predictions_with_truth_FOR_SCORING_ONLY.tsv')
    rows=[]
    for (case,method),part in joined.groupby(['case','method'],sort=True):
        assert len(part)==10
        row=dict(repetition=rep,case=case,group=CASE_GROUP[case],method=method)
        row.update(add_rates(count_outcomes(part),method));rows.append(row)
    # QTL calibration uses exactly the same tested candidate universe for every method.
    from .common import read_space
    found={kind:{r[0] for r in read_space(q/f'{kind}.cis.significant.txt',16)} for kind in ['lncRNA','protein_coding']}
    calibration=[]
    for case,part in truth.groupby('case'):
        for kind,col in [('lncRNA','eLncRNA'),('protein_coding','eGene')]:
            n=int(part[col].isin(found[kind]).sum())
            calibration.append(dict(repetition=rep,case=case,group=CASE_GROUP[case],transcript_class=kind,
                n_tested=10,n_detected=n,detection_rate=n/10,
                mean_anchor_ld_r2=float(part.ld_r2.mean()),min_anchor_ld_r2=float(part.ld_r2.min()),
                max_anchor_ld_r2=float(part.ld_r2.max())))
    return pd.DataFrame(rows),pd.DataFrame(calibration)

RATE_METRICS=['call_rate','edge_sensitivity','edge_fdp','noncausal_call_rate',
    'correct_direction_sensitivity','orientation_accuracy','directional_precision','directional_fdp',
    'wrong_direction_rate','statistical_association_fdp']

def aggregate(replicates):
    """Return scenario and stress-group statistics, resampling biological replicates."""
    reps=replicates.copy();grouped=[]
    counts=[c for c in reps if c.startswith('n_')]
    for (rep,group,method),part in reps.groupby(['repetition','group','method'],sort=True):
        row=dict(repetition=rep,case=group,group=group,method=method)
        for col in counts:row[col]=part[col].sum(min_count=1)
        row.update(add_rates({k:row[k] for k in counts},method))
        grouped.append(row)
    data_by_scope=[('case',reps),('group',pd.DataFrame(grouped))]
    rng=np.random.default_rng(2026111302);stats=[];totals=[]
    for scope,data in data_by_scope:
        for case,casepart in data.groupby('case',sort=True):
            indices=rng.integers(0,REPETITIONS,size=(BOOTSTRAPS,REPETITIONS))
            for method in METHODS:
                part=casepart.loc[casepart.method.eq(method)].sort_values('repetition')
                assert len(part)==REPETITIONS and list(part.repetition)==list(range(1,REPETITIONS+1))
                total=dict(scope=scope,case=case,group=part.group.iloc[0],method=method,repetitions=REPETITIONS)
                total.update({k:float(part[k].sum(min_count=1)) for k in counts});totals.append(total)
                for metric in RATE_METRICS:
                    x=part[metric].to_numpy(float);valid_reps=int(np.isfinite(x).sum())
                    if metric in ['orientation_accuracy','directional_precision'] and method!='Association':
                        numerator=part.n_correct_direction.to_numpy(float)
                        denominator=part['n_directed_true_mediated' if metric=='orientation_accuracy' else 'n_calls'].to_numpy(float)
                        point=numerator.sum()/denominator.sum() if denominator.sum() else np.nan
                        a=numerator[indices].sum(axis=1);b=denominator[indices].sum(axis=1)
                        boot=np.divide(a,b,out=np.full(BOOTSTRAPS,np.nan),where=b>0)
                        estimand='pooled ratio; replicate-cluster bootstrap'
                        mcse=np.nan
                    else:
                        point=float(np.nanmean(x)) if valid_reps else np.nan
                        boot=np.nanmean(x[indices],axis=1) if valid_reps else np.full(BOOTSTRAPS,np.nan)
                        estimand='mean replicate-level rate; zero-call FDP defined as zero' if metric.endswith('fdp') else 'mean replicate-level rate'
                        mcse=float(np.nanstd(x,ddof=1)/np.sqrt(valid_reps)) if valid_reps>1 else np.nan
                    valid=boot[np.isfinite(boot)]
                    lo,hi=np.quantile(valid,[.025,.975]) if len(valid)>1 else (np.nan,np.nan)
                    stats.append(dict(scope=scope,case=case,group=part.group.iloc[0],method=method,metric=metric,
                        estimate=point,lower=lo,upper=hi,monte_carlo_se=mcse,
                        bootstrap_se=float(valid.std(ddof=1)) if len(valid)>1 else np.nan,
                        valid_replicates=valid_reps,total_replicates=REPETITIONS,
                        valid_bootstrap_resamples=len(valid),estimand=estimand))
    return pd.DataFrame(stats),pd.DataFrame(totals)

def study_plan():
    return dict(purpose='Focused five-method benchmark for Reviewer 2 Point 4',
        repetitions=REPETITIONS,configuration=configuration(1),cases=CASES,methods=METHODS,
        candidate_pairs_per_dataset=130,independent_replicate_unit='biological dataset',
        comparison='Same datasets and candidate-pair universe; original shared QTL discovery for BN/BN+PCT/Full/MRPC',
        association='Spearman correlation of adjusted expression; BH q<0.05 across all 130 candidate pairs; no causal orientation and no QTL eligibility gate',
        causal_branch_rule='BN, BN+PCT and MRPC: branch A first if available, otherwise B; Full adds the original complementary consistency rule',
        mrpc='Official MRPC 3.2.0, LOND FDR=0.05 per trio; genotype node fixed as upstream; same measured-covariate residualization as BN',
        uncertainty='4000 bootstrap resamples of 100 biological replicates; common replicate IDs across methods within a stratum',
        fdr_definition='Mean per-replicate false discovery proportion, with FDP=0 when no calls; structural edge FDR excludes wrong directions, directional FDR includes them',
        association_caveat='Calls on LD/pleiotropy/confounding nonmediation controls are noncausal regulatory proxies, not necessarily statistical association false positives. Causal direction metrics are NA.',
        scope='Fixed N=350, one QTL/PCT threshold set and prespecified local-locus stress settings; not an estimate of GTEx/TCGA axis-level error rates',
        no_outcome_based_stopping=True,no_method_ranking_based_parameter_tuning=True)
