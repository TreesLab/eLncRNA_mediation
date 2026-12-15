"""Aggregate in repetition order, independent of parallel task completion order."""
from pathlib import Path
import argparse,json
import pandas as pd
from bench.power_study import finalize, summarize_repetitions
from bench.common import sha
from pooled_power_accuracy import run as pooled_accuracy

def paired_qtl(folder):
    cal=pd.read_csv(folder/'power_calibration_replicates.tsv',sep='\t')
    rows=[]
    keys=['background_transcripts','population','case','kind']
    metrics=['qtl_detection_rate','null_detection_rate']
    for key,part in cal.groupby(keys,sort=True):
        base=part.loc[part.condition.eq('equal_reliability')].set_index('repetition')
        for condition in ['lncRNA_lower_reliability','PCG_lower_reliability']:
            other=part.loc[part.condition.eq(condition)].set_index('repetition')
            assert set(base.index)==set(other.index)
            for rep in sorted(base.index):
                row=dict(zip(keys,key),condition=condition,repetition=rep)
                row.update({m:other.loc[rep,m]-base.loc[rep,m] for m in metrics})
                rows.append(row)
    raw=pd.DataFrame(rows)
    raw.to_csv(folder/'paired_qtl_differences_replicates.tsv',sep='\t',index=False,float_format='%.15g')
    result=summarize_repetitions(raw,keys+['condition'],metrics)
    result.to_csv(folder/'paired_qtl_differences.tsv',sep='\t',index=False,float_format='%.15g')


def aggregate_stage(folder, n):
    """Rebuild and verify one study's summaries in repetition order."""
    folder = Path(folder)
    results = []
    for rep in range(1,n+1):
        stem=folder/'replicate_metrics'/f'rep{rep:03d}'
        frames=tuple(pd.read_csv(str(stem)+f'.{kind}.tsv',sep='\t') for kind in ['calibration','impact','audit'])
        assert [len(x) for x in frames]==[24,63,6]
        assert all(set(x.repetition)=={rep} for x in frames)
        results.append(frames)
    finalize(folder,results)
    pooled_accuracy(folder)
    paired_qtl(folder)
    names=['power_calibration_replicates.tsv','power_impact_replicates.tsv',
        'measurement_audit_replicates.tsv','power_calibration.tsv','power_impact.tsv',
        'paired_differences_replicates.tsv','paired_differences.tsv',
        'pooled_direction_accuracy.tsv','paired_pooled_direction_accuracy.tsv',
        'paired_qtl_differences_replicates.tsv','paired_qtl_differences.tsv']
    before={name:sha(folder/name) for name in names}
    finalize(folder,results)
    pooled_accuracy(folder)
    paired_qtl(folder)
    after={name:sha(folder/name) for name in names}
    assert before==after,'Ordered aggregation is not reproducible'
    record=dict(repetition_order='ascending biological repetition ID',
        independent_of_parallel_completion_order=True,repeat_aggregation_exact=True,
        repetitions=n,files_sha256=after)
    (folder/'AGGREGATION_VERIFIED.json').write_text(json.dumps(record,indent=2))
    print(json.dumps(dict(stage=folder.name,pass_all=True,repetitions=n)))


def main(root):
    root = Path(root)
    for stage, n in [('primary', 100), ('background_sensitivity', 10)]:
        folder = root / stage
        assert json.loads((folder / 'RUN_COMPLETED.json').read_text())['completed_repetitions'] == n
        aggregate_stage(folder, n)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);a=p.parse_args();main(a.root)
