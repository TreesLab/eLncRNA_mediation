"""Call-weighted direction accuracy, with a paired repetition-cluster bootstrap."""
from pathlib import Path
import numpy as np
import pandas as pd

def run(folder):
    folder=Path(folder)
    data=pd.read_csv(folder/'power_impact_replicates.tsv',sep='\t')
    data=data.loc[data.method.eq('Full')]
    conditions=['equal_reliability','lncRNA_lower_reliability','PCG_lower_reliability']
    rng=np.random.default_rng(2026111242);rows=[];contrasts=[]
    for case,part in data.groupby('case',sort=True):
        reps=sorted(part.repetition.unique());n=len(reps)
        index=rng.integers(0,n,size=(4000,n));values={}
        for condition in conditions:
            sub=part.loc[part.condition.eq(condition)].set_index('repetition').loc[reps]
            assert len(sub)==n and sub.n_candidates.eq(10).all()
            correct=sub.correct_direction.to_numpy(float);calls=sub.directional_calls.to_numpy(float)
            assert np.array_equal(calls,correct+sub.wrong_direction.to_numpy()+sub.false_mediation.to_numpy())
            total=float(calls.sum());point=float(correct.sum()/total) if total else np.nan
            nums=correct[index].sum(axis=1);dens=calls[index].sum(axis=1)
            bootstrap=np.divide(nums,dens,out=np.full(4000,np.nan),where=dens>0)
            valid=bootstrap[np.isfinite(bootstrap)]
            lower,upper=np.quantile(valid,[.025,.975]) if len(valid)>1 else [np.nan,np.nan]
            if total:
                w=sub.direction_accuracy.to_numpy(float)
                weighted=np.average(w[calls>0],weights=calls[calls>0])
                assert np.isclose(weighted,point,rtol=0,atol=1e-14)
            rows.append(dict(case=case,condition=condition,n_paired_repetitions=n,
                n_candidates=int(sub.n_candidates.sum()),directional_calls=int(total),
                correct_direction=int(correct.sum()),estimate=point,lower=lower,upper=upper,
                bootstrap_se=valid.std(ddof=1) if len(valid)>1 else np.nan,n_valid_bootstrap=len(valid)))
            values[condition]=(point,bootstrap)
        baseline,base_boot=values[conditions[0]]
        for condition in conditions[1:]:
            point,boot=values[condition];diff=boot-base_boot;valid=diff[np.isfinite(diff)]
            lo,hi=np.quantile(valid,[.025,.975]) if len(valid)>1 else [np.nan,np.nan]
            contrasts.append(dict(case=case,condition=condition,n_paired_repetitions=n,
                estimate=point-baseline,lower=lo,upper=hi,n_valid_bootstrap=len(valid)))
    pd.DataFrame(rows).to_csv(folder/'pooled_direction_accuracy.tsv',sep='\t',index=False,float_format='%.15g')
    pd.DataFrame(contrasts).to_csv(folder/'paired_pooled_direction_accuracy.tsv',sep='\t',index=False,float_format='%.15g')
