import argparse
import copy
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import yaml
import pandas as pd
from .common import ROOT,tsv

def preflight(out):
    out=Path(out); out.mkdir(parents=True,exist_ok=True); results=[]
    for command,version in [('QTLtools','1.3.1'),('Rscript',None),('bcftools',None),
                            ('plink',None),('bgzip',None),('tabix',None),('snakemake',None)]:
        path=shutil.which(command)
        row=dict(component=command,installed=bool(path),path=path,version_output='')
        if path:
            r=subprocess.run([path,'--version'],capture_output=True,text=True,errors='replace')
            row['version_output']=(r.stdout+r.stderr)[:4000]
            if version: row['installed']=version in row['version_output']
        results.append(row)
    rscript=shutil.which('Rscript')
    if rscript:
        for pkg in ['bnlearn','ppcor','readr','qvalue','MRPC']:
            r=subprocess.run([rscript,'-e',f"cat(as.character(packageVersion('{pkg}')))"],capture_output=True,text=True)
            expected={'bnlearn':'4.9','ppcor':'1.1','MRPC':'3.2.0'}.get(pkg)
            results.append(dict(component='R/'+pkg,installed=r.returncode==0 and (not expected or r.stdout.strip()==expected),version_output=r.stdout+r.stderr))
    else:
        results.extend(dict(component='R/'+p,installed=False,version_output='Rscript unavailable')
                       for p in ['bnlearn','ppcor','readr','qvalue','MRPC'])
    payload=dict(platform=platform.platform(),components=results,pass_all=all(r['installed'] for r in results))
    (out/'environment.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
    return payload['pass_all']

def load(path):
    c=yaml.safe_load(Path(path).read_text(encoding='utf-8'))
    if c['genotypes']['assembly']!='GRCh38':
        raise ValueError('Original manuscript uses GRCh38. Provide matching coordinates or document a separate GRCh37 study.')
    return c

def execute(config,out,simulate_only=False):
    from .simulation import generate
    from .genotypes import normalize_input
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    from .checkpoints import fingerprint,restore,complete
    signature=fingerprint(config)
    if not simulate_only:
        saved=restore(out,signature)
        if saved is not None:
            print(f'Resumed completed dataset: {out.name}',flush=True)
            return saved
    c=copy.deepcopy(config); c['genotypes']['path']=str(normalize_input(c['genotypes'],out))
    data=out/'data'; truth=generate(c,data)
    if simulate_only: return
    from .qtl import discover
    from .inference import run_branches,predict_pairs
    from .scoring import score,audit_ld
    scores=[]
    for qa in sorted({t['qtl'] for t in c['thresholds']}):
        qdir=out/f'qtl_{qa}'; trios,cis=discover(data,qdir,c,qa)
        branches=run_branches(data,qdir,trios,c)
        for threshold in [t for t in c['thresholds'] if t['qtl']==qa]:
            path=qdir/f'pct_{threshold["pct"]}'; path.mkdir(exist_ok=True)
            pred=predict_pairs(data,branches,threshold['pct'],path/'predictions.tsv',cis)
            cc=copy.deepcopy(c); cc['threshold']=threshold
            table,joined=score(pred,truth,cc); scores.append(table)
            tsv(table,path/'metrics.tsv'); tsv(joined,path/'predictions_with_truth_FOR_SCORING_ONLY.tsv')
            audit_ld(data,joined,path/'causal_lead_ld.tsv')
    result=pd.concat(scores,ignore_index=True)
    complete(out,signature,result)
    print(f'Completed dataset: {out.name}',flush=True)
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('command',choices=['preflight','simulate','run','calibrate','test'])
    p.add_argument('--config',default='config.yaml'); p.add_argument('--out',default='results')
    a=p.parse_args(); out=Path(a.out)
    if a.command=='preflight': return 0 if preflight(out) else 2
    if a.command=='test':
        return subprocess.call([sys.executable,'-m','pytest',str(ROOT/'tests'),'-v',f'--junitxml={out}/pytest.xml'])
    c=load(a.config)
    if a.command=='simulate': execute(c,out,True); return 0
    if not preflight(out/'acceptance'):
        print('BLOCKED: original QTLtools/R environment unavailable. See acceptance/environment.json',file=sys.stderr)
        return 2
    tables=[]; jobs=[]
    if a.command=='calibrate':
        for h in c['calibration']['h2']:
            for b in c['calibration']['mediation']:
                cc=copy.deepcopy(c); cc['setting_id']=f'h{h}_b{b}'; cc['simulation'].update(h2_L=h,h2_E=h,mediation=b,
                    id=f'cal_h{h}_b{b}')
                jobs.append((cc,out/f'h{h}_b{b}'))
    else:
        for n in c['benchmark']['sample_sizes']:
            for rep in range(1,c['benchmark']['repetitions']+1):
                cc=copy.deepcopy(c); cc['simulation'].update(sample_size=n,repetition=rep,
                    seed=c['simulation']['seed']+rep*100003+n,id=f'n{n}_rep{rep}')
                jobs.append((cc,out/f'n{n}_rep{rep}'))
    workers=int(c['benchmark'].get('workers',1))
    if workers>1:
        from concurrent.futures import ProcessPoolExecutor,as_completed
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures=[pool.submit(execute,cc,path) for cc,path in jobs]
            tables=[]
            for f in as_completed(futures):
                tables.append(f.result())
                pd.concat(tables,ignore_index=True).to_csv(out/'completed_dataset_metrics.tsv',sep='\t',index=False)
    else:
        tables=[execute(cc,path) for cc,path in jobs]
    from .scoring import summarize
    from .figures import draw
    summary=summarize(pd.concat(tables,ignore_index=True),out)
    draw(summary,out/'figures')
    (out/'RUN_COMPLETED.json').write_text(json.dumps(dict(executed=True,purpose=c['purpose'],
        publication_ready=False,note='Acceptance and calibration review required; see TECHNICAL_REPORT.md'),indent=2))
    return 0

if __name__=='__main__': sys.exit(main())
