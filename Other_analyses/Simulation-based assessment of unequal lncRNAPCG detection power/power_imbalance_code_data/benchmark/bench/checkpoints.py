"""Content-bound dataset checkpoints; partial QTL commands have separate checkpoints."""
import hashlib
import json
import os
from pathlib import Path
import pandas as pd
from .common import ROOT,sha

def fingerprint(config):
    sources={str(p.relative_to(ROOT)):sha(p) for folder in ['bench','scripts']
             for p in sorted((ROOT/folder).rglob('*')) if p.suffix in ['.py','.R']}
    inputs={}
    for field in ['path','annotation_path']:
        p=Path(config['genotypes'].get(field,''))
        if p.is_file(): inputs[field]=sha(p)
        elif field=='path' and config['genotypes'].get('format')=='plink':
            for ext in ['.bed','.bim','.fam']:
                part=Path(str(p)+ext)
                if not part.is_file(): raise FileNotFoundError(part)
                inputs[field+ext]=sha(part)
    payload=dict(config=config,sources=sources,genotype_inputs=inputs)
    return hashlib.sha256(json.dumps(payload,sort_keys=True).encode()).hexdigest()

def restore(out,signature):
    out=Path(out); marker=out/'DATASET_COMPLETED.json'
    if not marker.exists(): return None
    saved=json.loads(marker.read_text())
    if saved['signature']!=signature: return None
    for name,expected in saved['critical_sha256'].items():
        p=out/name
        if not p.is_file() or sha(p)!=expected: return None
    return pd.read_csv(out/'dataset_metrics.tsv',sep='\t')

def complete(out,signature,table):
    out=Path(out)
    table.to_csv(out/'dataset_metrics.tsv',sep='\t',index=False)
    # Inference and scoring artifacts are checked before any completed dataset is reused.
    files=[p for p in out.rglob('*') if p.is_file() and (
        p.name=='dataset_metrics.tsv' or 'data'==str(p.relative_to(out).parts[0]) or p.suffix in ['.tsv','.json'] and
        p.name!='DATASET_COMPLETED.json' and not p.name.endswith('.completed.json'))]
    critical={str(p.relative_to(out)):sha(p) for p in files}
    payload=dict(signature=signature,critical_sha256=critical,
                 note='Full raw QTL outputs are retained; this checkpoint validates inference/scoring artifacts.')
    temp=out/'DATASET_COMPLETED.json.tmp'
    temp.write_text(json.dumps(payload,indent=2))
    os.replace(temp,out/'DATASET_COMPLETED.json')
