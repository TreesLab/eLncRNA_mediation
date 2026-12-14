"""Rebuild reporting from preserved measured inference outputs; never rerun/select methods by truth."""
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import pandas as pd
from bench.common import tsv
from bench.inference import predict_pairs,MODELS
from bench.scoring import score,audit_ld,summarize
from bench.figures import draw

def rescore(root):
    root=Path(root); tables=[]
    for config in sorted(root.glob('*/data/config.json')):
        c=json.loads(config.read_text()); data=config.parent; base=data.parent
        truth=pd.read_csv(data/'ground_truth.tsv',sep='\t')
        for qdir in sorted(base.glob('qtl_*')):
            qa=float(qdir.name.split('_',1)[1]); branches=pd.read_csv(qdir/'branch_predictions.tsv',sep='\t')
            if 'mrpc_class' in branches:
                for branch in ['A','B']:
                    mask=branches.branch.eq(branch)
                    branches.loc[mask,'mrpc_model']=branches.loc[mask,'mrpc_class'].map({
                        'cis_to_trans':MODELS[branch]['m1'],'trans_to_cis':MODELS[branch]['m2'],
                        'no_transcript_edge':'nonmediated','undirected':'unassigned'})
                tsv(branches,qdir/'branch_predictions.tsv')
            cis={k:qdir/f'{k}.cis.significant.txt' for k in ['lncRNA','protein_coding']}
            for threshold in [t for t in c['thresholds'] if t['qtl']==qa]:
                out=qdir/f'pct_{threshold["pct"]}'; out.mkdir(exist_ok=True)
                pred=predict_pairs(data,branches,threshold['pct'],out/'predictions.tsv',cis)
                c['threshold']=threshold
                table,joined=score(pred,truth,c); tables.append(table)
                tsv(table,out/'metrics.tsv'); tsv(joined,out/'predictions_with_truth_FOR_SCORING_ONLY.tsv')
                audit_ld(data,joined,out/'causal_lead_ld.tsv')
    if not tables: raise ValueError('No completed inference datasets')
    summary=summarize(pd.concat(tables,ignore_index=True),root); draw(summary,root/'figures')
    print(f'Rebuilt reporting for {len(tables)} completed dataset/threshold combinations.')

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('root'); rescore(p.parse_args().root)
