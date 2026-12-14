"""Fast rescoring of bundled predictions and truth, without repeating QTL discovery."""
from pathlib import Path
import json,sys
import pandas as pd
from bench.reviewer_benchmark import count_outcomes,add_rates,aggregate,CASE_GROUP

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/deliver')
results=root/'results'
pred=pd.read_csv(results/'five_method_pair_predictions.tsv',sep='\t')
truth=pd.read_csv(results/'ground_truth_pairs.tsv',sep='\t')
assert len(pred)==65000 and len(truth)==13000
joined=pred.merge(truth,on=['repetition','eLncRNA','eGene'],validate='many_to_one')
assert len(joined)==len(pred)
rows=[]
for (rep,case,method),part in joined.groupby(['repetition','case','method'],sort=True):
    row=dict(repetition=rep,case=case,group=CASE_GROUP[case],method=method)
    row.update(add_rates(count_outcomes(part),method));rows.append(row)
reps=pd.DataFrame(rows)
pd.testing.assert_frame_equal(reps,pd.read_csv(results/'replicate_results.tsv',sep='\t'),check_dtype=False,rtol=1e-11,atol=1e-12)
stats,counts=aggregate(reps)
for value,name in [(stats,'statistics.tsv'),(counts,'counts.tsv')]:
    pd.testing.assert_frame_equal(value,pd.read_csv(results/name,sep='\t'),check_dtype=False,rtol=1e-11,atol=1e-12)
print(json.dumps(dict(pass_all=True,pair_predictions=65000,truth_pairs=13000,
    replicate_counts_and_summary_statistics_reproduced=True)))
