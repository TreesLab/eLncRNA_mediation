"""Prepare typed, English workbook tables from the completed, audited benchmark."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from bench.reviewer_benchmark import CASES,METHODS

OUT=Path('/deliver')
LABEL={'Association':'Association','BN':'BN alone','BN_PCT':'BN plus PCT','Full':'Full framework','MRPC':'MRPC-LOND'}
GROUPS=['Independent null','Low LD','High LD','Pleiotropy','Confounding']
METRICS={'edge_fdp':'Structural-edge FDR','directional_fdp':'Directional FDR',
 'orientation_accuracy':'Orientation accuracy','correct_direction_sensitivity':'Correct-direction sensitivity',
 'noncausal_call_rate':'Noncausal call rate','call_rate':'Call rate','edge_sensitivity':'Edge sensitivity',
 'directional_precision':'Directional precision','wrong_direction_rate':'Wrong-direction rate',
 'statistical_association_fdp':'Statistical-association FDR'}

def clean(value):
    if value is None or (not isinstance(value,(list,dict)) and pd.isna(value)):return 'NA'
    if isinstance(value,np.generic):return value.item()
    return value
def table(frame):return [[clean(v) for v in row] for row in [frame.columns.tolist(),*frame.values.tolist()]]
def summary(stats,counts,scope):
    rows=[]
    for case in (GROUPS if scope=='group' else [c['name'] for c in CASES]):
        for method in METHODS:
            stat=stats.loc[stats.scope.eq(scope)&stats['case'].eq(case)&stats.method.eq(method)].set_index('metric')
            count=counts.loc[counts.scope.eq(scope)&counts['case'].eq(case)&counts.method.eq(method)].iloc[0]
            rows.append([case,LABEL[method],int(count.n_candidates),int(count.n_calls),
                *[clean(stat.at[m,'estimate']) for m in ['edge_sensitivity','edge_fdp','directional_fdp',
                    'orientation_accuracy','correct_direction_sensitivity']]])
    return [['Stress condition' if scope=='group' else 'Scenario','Method','Candidate pairs','Calls',
        'Edge sensitivity','Structural-edge FDR','Directional FDR','Orientation accuracy','Correct-direction sensitivity'],*rows]

def main():
    assert json.loads((OUT/'RUN_COMPLETED.json').read_text())['completed_datasets']==100
    audit=json.loads((OUT/'reproducibility/FINAL_INDEPENDENT_AUDIT.json').read_text());assert audit['pass_all']
    stats=pd.read_csv(OUT/'results/statistics.tsv',sep='\t');counts=pd.read_csv(OUT/'results/counts.tsv',sep='\t')
    reps=pd.read_csv(OUT/'results/replicate_results.tsv',sep='\t');qtl=pd.read_csv(OUT/'results/qtl_detection_replicates.tsv',sep='\t')
    guide=[['Worksheet','Contents'],['Summary','Primary five-method comparison by stress condition. Rates are point estimates.'],
        ['Scenario Results','Separate forward, reverse and nonmediated controls for all 13 scenarios.'],
        ['Statistics and CIs','Point estimates, 95% cluster-bootstrap intervals and uncertainty for every metric.'],
        ['Replicate Results','Counts and rates for each dataset, scenario and method. One row per replicate-case-method.'],
        ['QTL Detection','lncRNA and PCG cis-QTL detection and realized anchor LD by replicate and scenario.'],
        ['Study Design','Simulation settings, method definitions, denominators, limitations and sources.']]
    findings=[['Condition','Observed result'],
        ['LD','Full retains high orientation accuracy under both LD settings.'],
        ['Pleiotropy','Full and BN show frequent direction errors. MRPC makes few direction calls and also has limited accuracy among calls.'],
        ['Confounding','Full is accurate on called true edges but also calls nonmediated pairs. MRPC has lower observed false discovery with lower sensitivity.'],
        ['Ablation','PCT changes little in these settings. Complementary consistency yields small changes. Full is not universally superior.']]
    definitions=[['Metric','Interpretation'],
        ['Edge sensitivity','Calls on truly mediated pairs / all truly mediated pairs. Association is evaluated as an undirected regulatory proxy.'],
        ['Structural-edge FDR','Mean replicate-level noncausal calls / max(all calls, 1). Association: noncausal regulatory-proxy FDP.'],
        ['Directional FDR','Mean replicate-level (noncausal calls + wrong-direction calls) / max(all calls, 1).'],
        ['Orientation accuracy','Correct / all directed calls on truly mediated pairs, pooled across replicates. Null calls are assessed separately.'],
        ['Correct-direction sensitivity','Correct directed calls / all truly mediated pairs. Includes pairs without detected QTLs or a direction call.'],
        ['Noncausal call rate','Calls / all structurally nonmediated pairs. Association calls may reflect real marginal correlations.'],
        ['Calls','Significant associations for Association. Directed transcript edges for the four directional methods.'],
        ['NA','Not applicable or undefined. Association has no causal orientation. Pure null scenarios have no true direction.']]
    design=[['Item','Specification'],
        ['Purpose','Reviewer 2, Point 4: a focused ablation and relevant-method benchmark under LD, pleiotropy and confounding.'],
        ['Replicate unit','100 independently seeded biological datasets. Methods share each dataset and the same prespecified 130 candidate pairs.'],
        ['Cohort and candidate universe','N = 350 per dataset. Thirteen scenarios x 10 pairs = 130 pairs. Across 100 datasets: 13,000 pair observations per method.'],
        ['Genotypes','Real 503-person European reference panel, GRCh38, 2,400 SNPs in 24 windows across 22 autosomes. Cohort-specific MAF and HWE filtering.'],
        ['Independence scope','Datasets are independent draws conditional on the same reference panel. Pair-level observations within a dataset can share loci and are not independent replicates.'],
        ['Background expression','2,000 background transcripts: 25% lncRNA, 75% PCG. Genetic-effect indicator Bernoulli(0.5), nonzero genetic variance control Uniform(0.02, 0.30).'],
        ['Structural expression','One standardized causal SNP per genetic input. Direct genetic coefficients 0.5; mediation coefficient 0.6; residual SD sqrt(0.75).'],
        ['Genetic variance controls','h_L = h_E = 0.25 controls exogenous genetic inputs. These values do not specify total heritability of downstream transcripts.'],
        ['Measured covariates','Two measured covariates and five genotype principal components, each with coefficient 0.15 in structural expression.'],
        ['Expression processing','Rank-based inverse-normal transformation followed by measured-covariate residualization for QTL, BN and MRPC analyses.'],
        ['PCT expression processing','Original implementation retained: Spearman expression correlation and SNP-conditioned correlation use normalized expression.'],
        ['QTL discovery','Original QTLtools 1.3.1 procedures. Cis window 1 Mb, 1,000 cis permutations and 100 trans permutations per branch. Two complementary branches.'],
        ['QTL thresholds','QTL FDR 0.05. Original cis qvalue and trans rank-count/Stouffer implementation retained. No claim of causal-axis FDR control.'],
        ['Local-locus scope','The original trans --window 1 bp setting allows local genes. This benchmark tests local-locus stress settings, not a genome-wide distant-trans discovery study.'],
        ['PCT thresholds','Both unadjusted and SNP-conditioned Spearman P values < 0.05. No parameter changes based on method rankings.'],
        ['Association baseline','Spearman correlation of adjusted expression, BH q < 0.05 over all 130 pairs. No QTL eligibility gate and no causal direction.'],
        ['BN alone','Original bnlearn 4.9 BGe model selection on QTL-discovered trios. Branch A first when available, otherwise branch B. No PCT filter.'],
        ['BN plus PCT','The same BN model selection after the original PCT filters. Branch A first when passing, otherwise branch B.'],
        ['Full framework','BN plus PCT followed by original complementary-trio consistency. A single passing branch is retained. Conflicting passing branches are not directed calls.'],
        ['Full-framework scope','Full denotes regulatory-axis inference through complementary-trio consistency. Downstream GWAS annotations and disease-evidence tiers are outside this structural-edge benchmark.'],
        ['MRPC-LOND','Official MRPC 3.2.0 with LOND FDR = 0.05 per trio. Genotype fixed upstream, same adjusted expression and discovered QTL trios as BN.'],
        ['MRPC branch rule','Branch A first when available, otherwise branch B. Undirected transcript edges and absent QTL trios yield no direction call.'],
        ['Comparator scope','MRPC-LOND is the relevant eQTL-anchored network method used by Kvamme et al. (2025). This is not a replication of their entire GTEx or PrC analysis.'],
        ['Version difference','Kvamme et al. used MRPC 3.0.0. This benchmark uses the official available MRPC 3.2.0 implementation.'],
        ['Common eligibility','All four directional methods share QTL discovery. The evaluation denominator includes every candidate, including QTL failures and abstentions.'],
        ['Truth isolation','Candidate identifiers are prespecified. Inference uses observed inputs only. Structural truth is joined after five-method predictions have been written.'],
        ['LD conditions','Low LD target r2 = 0.1 and high LD target r2 = 0.9, tolerance 0.1. Each includes L-to-E, E-to-L and correlated-SNP nonmediation controls.'],
        ['Pleiotropy conditions','Forward and reverse mediation with an additional direct SNP-to-downstream effect of 0.3. Nonmediation control: the same SNP directly affects both transcripts.'],
        ['Confounding conditions','Forward, reverse and nonmediated models with an unobserved shared U and loading 0.5 on both transcripts. U is never provided to inference.'],
        ['Independent null','No genetic or transcript mediation effect, but measured covariates still enter the expression model and are adjusted in the association baseline.'],
        ['Default anchor LD','Other scenarios use target anchor-SNP r2 = 0.5 +/- 0.1. In shared-SNP models, the second anchor marks transcript location, not a second causal input.'],
        ['Mixture prevalence','Eight mediated and five nonmediated scenarios, 10 pairs each. Grouped FDR depends on this artificial mixture, not on real-axis prevalence.'],
        ['Edge FDR estimand','Mean over all 100 datasets of noncausal calls / max(calls, 1). A zero-call dataset contributes FDP = 0. Wrong directions are excluded here.'],
        ['Directional FDR estimand','Mean over all 100 datasets of (wrong directions + noncausal calls) / max(calls, 1). Association: NA.'],
        ['Orientation accuracy estimand','Sum(correct directions) / sum(directed calls on truly mediated pairs). Pooled ratio; nonmediated calls excluded.'],
        ['Directional precision estimand','Sum(correct directions) / sum(all directed calls). Includes null errors in the denominator.'],
        ['Correct-direction sensitivity','Mean replicate-level correct calls / all truly mediated pairs. Low sensitivity cannot be interpreted as high specificity.'],
        ['Association interpretation','Structural-edge FDR for Association measures noncausal regulatory proxies. LD, pleiotropy and confounding may produce true statistical associations without mediation.'],
        ['Multiplicity scope','Association BH adjustment is performed across all 130 candidate pairs. Subset-specific FDR estimates need not equal the nominal 0.05 threshold.'],
        ['Statistical association errors','Statistical-association FDR in the long statistics table counts only calls on independent-null pairs. It is distinct from noncausal regulatory-proxy FDP.'],
        ['Uncertainty','95% percentile intervals from 4,000 bootstrap resamples of 100 whole datasets. Common sampled dataset IDs across methods within a stratum.'],
        ['Zero counts and NA','No calls: FDP = 0, precision/accuracy undefined. No truly mediated pairs: sensitivity/accuracy undefined. Association direction metrics always NA.'],
        ['Boundary intervals','An observed zero error rate and a degenerate bootstrap interval do not establish a true population error rate of zero.'],
        ['Monte Carlo precision','Monte Carlo SE is provided for mean replicate-level rates. Pooled ratio metrics have bootstrap SE instead.'],
        ['Random seeds','Dataset seed = 2026111301 + repetition * 100003 + 350, repetition 1..100. Bootstrap seed = 2026111302.'],
        ['Validation','30 automated tests passed. All 100 raw archives byte-verified; an independent audit reclassified 65,000 predictions and reproduced summary statistics.'],
        ['Interpretation limit','Controlled local-locus simulations at one sample size and threshold set. Rates are not estimates of axis-level error rates in real GTEx or TCGA data.'],
        ['Comparator primary source','Kvamme et al. (2025), Genetics, iyaf064. https://doi.org/10.1093/genetics/iyaf064'],
        ['Comparator full text','https://pmc.ncbi.nlm.nih.gov/articles/PMC12135172/'],
        ['Genotype provenance','See reference/reference.provenance.json and checksums in the companion code/data archive.'],
        ['Exact implementation','Companion archive contains frozen source, public genotype reference, environment locks, runner, tests, audit and all numeric result tables.']]
    stats=stats.copy();stats['method']=stats.method.map(LABEL);stats['metric']=stats.metric.map(METRICS)
    stats=stats.rename(columns={'scope':'Scope','case':'Scenario or condition','group':'Stress condition','method':'Method','metric':'Metric',
        'estimate':'Estimate','lower':'95% CI lower','upper':'95% CI upper','monte_carlo_se':'Monte Carlo SE','bootstrap_se':'Bootstrap SE',
        'valid_replicates':'Replicates with defined rate','total_replicates':'Total replicates',
        'valid_bootstrap_resamples':'Defined bootstrap resamples','estimand':'Estimand'})
    # Preserve machine-readable source column names in detailed tables for direct code matching.
    payload=dict(sheets=[
        dict(name='Summary',title='Five-method benchmark',subtitle='100 datasets, N = 350. Point estimates below; 95% intervals in Statistics and CIs.',
            note='Association has no inferred direction. Its structural-edge FDR measures noncausal regulatory proxies.',
            blocks=[dict(row=6,table=summary(pd.read_csv(OUT/'results/statistics.tsv',sep='\t'),counts,'group'),kind='summary'),
                    dict(row=33,table=findings,kind='findings'),dict(row=40,table=guide,kind='guide'),
                    dict(row=50,table=definitions,kind='definitions')]),
        dict(name='Scenario Results',title='Results by structural scenario',subtitle='100 datasets x 10 candidate pairs per scenario. Forward, reverse and nonmediation controls remain separate.',
            blocks=[dict(row=6,table=summary(pd.read_csv(OUT/'results/statistics.tsv',sep='\t'),counts,'case'),kind='summary')]),
        dict(name='Statistics and CIs',title='Estimates and uncertainty',subtitle='95% percentile intervals resample whole biological datasets, preserving within-dataset dependence.',
            blocks=[dict(row=6,table=table(stats),kind='statistics')]),
        dict(name='Replicate Results',title='Replicate-level method outcomes',subtitle='Original count and rate column names match results/replicate_results.tsv in the companion archive.',
            blocks=[dict(row=6,table=table(reps),kind='replicates')]),
        dict(name='QTL Detection',title='Cis-QTL detection and anchor LD',subtitle='Diagnostic detection rates on the same candidate universe. These rates are not final-axis error rates.',
            blocks=[dict(row=6,table=table(qtl),kind='qtl')]),
        dict(name='Study Design',title='Protocol and interpretation',subtitle='Frozen design and metric definitions for the focused Reviewer 2, Point 4 benchmark.',
            blocks=[dict(row=6,table=design,kind='design')])])
    (OUT/'results/workbook_payload.json').write_text(json.dumps(payload,ensure_ascii=True,allow_nan=False,indent=2))
    print(json.dumps({'sheets':len(payload['sheets']),'summary_rows':25,'case_rows':65,'statistics_rows':len(stats),'replicate_rows':len(reps),'qtl_rows':len(qtl)}))

if __name__=='__main__':main()
