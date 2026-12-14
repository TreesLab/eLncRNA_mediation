"""Independent known-count check of pooled ratios and empirical FDR conventions."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from bench.reviewer_benchmark import METHODS,count_outcomes,add_rates,aggregate

rows=[]
for rep in range(1,101):
    for case,truth in [('causal','L_to_E'),('null','none')]:
        for method in METHODS:
            if method=='Association':
                n=10 if case=='causal' else int(rep%2==1)
                predictions=['associated']*n+['unassigned']*(10-n)
            elif case=='null':
                n=int(rep%2==1);predictions=['L_to_E']*n+['unassigned']*(10-n)
            elif rep%2:predictions=['L_to_E']+['unassigned']*9
            else:predictions=['L_to_E']*5+['E_to_L']*5
            frame=pd.DataFrame(dict(method=[method]*10,truth_direction=[truth]*10,
                prediction=predictions,case=[case]*10))
            row=dict(repetition=rep,case=case,group='test',method=method)
            row.update(add_rates(count_outcomes(frame),method));rows.append(row)
stats,_=aggregate(pd.DataFrame(rows))
def point(scope,case,method,metric):
    p=stats.loc[stats.scope.eq(scope)&stats.case.eq(case)&stats.method.eq(method)&stats.metric.eq(metric)]
    assert len(p)==1
    return float(p.estimate.iloc[0])
for method in METHODS[1:]:
    assert np.isclose(point('case','causal',method,'orientation_accuracy'),6/11)
    assert np.isclose(point('case','null',method,'edge_fdp'),.5)
    assert np.isclose(point('group','test',method,'edge_fdp'),.25)
    assert np.isclose(point('group','test',method,'directional_fdp'),.5)
    assert np.isclose(point('group','test',method,'directional_precision'),.5)
assert np.isnan(point('group','test','Association','orientation_accuracy'))
result=dict(pass_all=True,pooled_accuracy_is_ratio_of_summed_counts=True,
    empirical_fdr_includes_no_call_replicates_as_zero=True,association_direction_not_forced=True)
out=Path('/deliver/reproducibility');out.mkdir(parents=True,exist_ok=True)
(out/'AGGREGATION_DEFINITION_TEST.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result))
