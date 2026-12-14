"""The only analytical module allowed to read structural ground truth."""
import numpy as np
import pandas as pd
from .common import tsv
from .genotypes import load_vcf,standardize

def ratio(num,den):
    return float(num)/den if den else np.nan

def metrics(df):
    truth=df.truth_direction; pred=df.prediction
    positive=truth.eq('L_to_E'); predicted=pred.eq('L_to_E')
    directional=pred.isin(['L_to_E','E_to_L']); correct=directional & pred.eq(truth)
    tp=int((positive&predicted).sum()); fp=int((~positive&predicted).sum())
    neg=int((~positive).sum()); pos=int(positive.sum()); calls=int(predicted.sum())
    causal=truth.isin(['L_to_E','E_to_L']); ntrue=int(causal.sum())
    associated=pred.eq('associated'); nassoc=int(associated.sum())
    result=dict(n_candidates=len(df),n_true_L_to_E=pos,n_negative_L_to_E=neg,n_predicted_L_to_E=calls,
        true_positive=tp,false_positive=fp,
        false_mediation=int((predicted&truth.eq('none')).sum()),
        wrong_direction=int((predicted&truth.eq('E_to_L')).sum()),
        fdp=ratio(fp,calls),precision=ratio(tp,calls),sensitivity=ratio(tp,pos),
        false_positive_rate=ratio(fp,neg),specificity=ratio(neg-fp,neg),
        n_directional=int(directional.sum()),n_direction_correct=int(correct.sum()),
        direction_accuracy=ratio(int(correct.sum()),int(directional.sum())),
        directional_false_mediation=int((directional&truth.eq('none')).sum()),
        n_associated=nassoc,association_fdp=ratio(int((associated&~causal).sum()),nassoc),
        association_sensitivity=ratio(int((associated&causal).sum()),ntrue),
        fraction_true_qtl_detected=ratio(int((causal&(df.qtl_detected_L|df.qtl_detected_E)).sum()),ntrue),
        fraction_true_eligible=ratio(int((causal&df.branches_constructed.gt(0)).sum()),ntrue),
        fraction_true_two_branches=ratio(int((causal&df.branches_constructed.eq(2)).sum()),ntrue),
        fraction_at_least_one_branch=ratio(int(df.branches_constructed.gt(0).sum()),len(df)),
        fraction_two_branches=ratio(int(df.branches_constructed.eq(2).sum()),len(df)),
        fraction_passing_pct=ratio(int(df.branches_passing_pct.gt(0).sum()),len(df)),
        fraction_conflicting=ratio(int(pred.eq('conflicting').sum()),len(df)),
        fraction_unassigned=ratio(int(pred.eq('unassigned').sum()),len(df)),
        fraction_retained=ratio(int(pred.isin(['L_to_E','E_to_L','independent','nonmediated']).sum()),len(df)))
    result['fraction_retained_directional_axes']=ratio(int(directional.sum()),len(df))
    result['n_true_E_to_L']=int(truth.eq('E_to_L').sum())
    result['n_predicted_E_to_L']=int(pred.eq('E_to_L').sum())
    reverse_correct=int((truth.eq('E_to_L')&pred.eq('E_to_L')).sum())
    result['sensitivity_E_to_L']=ratio(reverse_correct,result['n_true_E_to_L'])
    result['precision_E_to_L']=ratio(reverse_correct,result['n_predicted_E_to_L'])
    result['directional_sensitivity']=ratio(int(correct.sum()),ntrue)
    if len(df) and df.method.iloc[0]=='Association':
        for key in ['fdp','precision','sensitivity','false_positive_rate','specificity','direction_accuracy',
                    'sensitivity_E_to_L','precision_E_to_L','directional_sensitivity']:
            result[key]=np.nan
    return result

def score(predictions,truth,config):
    joined=predictions.merge(truth,on=['eLncRNA','eGene'],validate='many_to_one')
    if len(joined)!=len(predictions): raise ValueError('Prediction/truth universe mismatch')
    output=[]
    groups=[('all','all',joined)]
    groups += [('scenario',str(k),v) for k,v in joined.groupby('scenario')]
    groups += [('case',str(k),v) for k,v in joined.groupby('case')]
    for stratum,value,part in groups:
        for method,df in part.groupby('method'):
            for analysis,d in [('end_to_end',df),('conditional',df.loc[df.eligible])]:
                output.append(dict(setting_id=config.get('setting_id','baseline'),simulation_id=config['simulation']['id'],repetition=config['simulation']['repetition'],
                    seed=config['simulation']['seed'],sample_size=config['simulation']['sample_size'],
                    qtl_alpha=config['threshold']['qtl'],pct_alpha=config['threshold']['pct'],
                    stratum=stratum,stratum_value=value,method=method,analysis=analysis,**metrics(d)))
    return pd.DataFrame(output),joined

def audit_ld(data,joined,out):
    G,V,_,_=load_vcf(data/'genotypes.vcf'); index={s:i for i,s in enumerate(V.snp_id)}
    rows=[]
    for r in joined.drop_duplicates(['eLncRNA','eGene']).itertuples():
        for branch,lead in [('A',r.branch_A_snp),('B',r.branch_B_snp)]:
            for target in sorted(set(str(r.causal_snps_L).split(';')+str(r.causal_snps_E).split(';'))):
                if target not in index: continue
                value=float(np.corrcoef(G[index[lead]],G[index[target]])[0,1]**2) if lead in index else np.nan
                rows.append(dict(eLncRNA=r.eLncRNA,eGene=r.eGene,branch=branch,lead_snp=lead,
                                 causal_snp=target,ld_r2=value))
    tsv(pd.DataFrame(rows,columns=['eLncRNA','eGene','branch','lead_snp','causal_snp','ld_r2']),out)

def summarize(replicates,out):
    from pathlib import Path
    out=Path(out); tsv(replicates,out/'benchmark_replicates.tsv')
    group=['setting_id','sample_size','qtl_alpha','pct_alpha','stratum','stratum_value','method','analysis']
    numeric=[c for c in replicates.select_dtypes(include='number').columns if c not in group+['repetition','seed']]
    rows=[]; rng=np.random.default_rng(819)
    for key,part in replicates.groupby(group,dropna=False):
        for metric in numeric:
            values=part[metric].dropna().to_numpy(float); n=len(values)
            if not n: mean=low=high=np.nan
            else:
                mean=values.mean()
                if n<2: low=high=np.nan
                else:
                    boot=rng.choice(values,size=(2000,n),replace=True).mean(axis=1)
                    low,high=np.quantile(boot,[.025,.975])
            rows.append(dict(zip(group,key),metric=metric,mean=mean,lower=low,upper=high,
                             n_valid_repetitions=n,n_repetitions=len(part)))
    summary=pd.DataFrame(rows); tsv(summary,out/'benchmark_summary.tsv')
    selections={'false_discoveries':['fdp','false_mediation','wrong_direction','association_fdp',
                    'n_predicted_L_to_E','false_positive','true_positive','n_associated'],
       'direction_accuracy':['direction_accuracy','n_directional','n_direction_correct'],
       'power_sensitivity':['sensitivity','precision','directional_sensitivity','sensitivity_E_to_L','precision_E_to_L',
            'n_true_E_to_L','n_predicted_E_to_L','fraction_true_qtl_detected','fraction_true_eligible'],
       'scenario_comparison':None,'threshold_sensitivity':None}
    for filename,metrics_ in selections.items():
        tsv(summary if metrics_ is None else summary.loc[summary.metric.isin(metrics_)],out/f'{filename}.tsv')
    return summary
