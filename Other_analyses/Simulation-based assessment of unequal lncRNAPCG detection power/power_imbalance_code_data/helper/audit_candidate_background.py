"""Compare actual candidate matrices after changing background transcript count."""
from pathlib import Path
import argparse,hashlib,io,json,subprocess,tarfile
import numpy as np
import pandas as pd

CONDITIONS=['equal_reliability','lncRNA_lower_reliability','PCG_lower_reliability']
MATRICES=['expression_sem.tsv','expression_observed.tsv','expression_normalized.tsv','expression_adjusted.tsv']

def read_candidates(stage,rep):
    index=json.loads((stage/'archive_index'/f'rep{rep:03d}.json').read_text())
    archive=stage/index['archive']
    assert archive.stat().st_size==index['archive_bytes']
    wanted={f'{c}/data/{m}' for c in CONDITIONS for m in MATRICES}
    result={};candidate_ids={}
    process=subprocess.Popen(['zstd','-d','-q','-c',str(archive)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
    try:
        with tarfile.open(fileobj=process.stdout,mode='r|') as tar:
            for member in tar:
                if not member.isfile():continue
                name='/'.join(Path(member.name).parts[1:])
                if name in {f'{c}/data/candidates.tsv' for c in CONDITIONS}:
                    content=tar.extractfile(member).read()
                    assert hashlib.sha256(content).hexdigest()==index['files_sha256'][name]
                    frame=pd.read_csv(io.BytesIO(content),sep='\t')
                    candidate_ids[name.split('/')[0]]=set(frame.eLncRNA)|set(frame.eGene)
                if name not in wanted:continue
                # Hash the full member, retaining only the first 60 candidate rows.
                digest=hashlib.sha256();head=[]
                for i,line in enumerate(tar.extractfile(member)):
                    digest.update(line)
                    if i<=60:head.append(line)
                assert digest.hexdigest()==index['files_sha256'][name]
                frame=pd.read_csv(io.BytesIO(b''.join(head)),sep='\t').set_index('pid')
                assert len(frame)==60 and set(frame.index)==candidate_ids[name.split('/')[0]]
                result[name]=frame
                if set(result)==wanted:break
        assert set(result)==wanted
    finally:
        process.stdout.close()
        if process.poll() is None:process.terminate()
        process.wait()
    return result

def run(root):
    root=Path(root);rows=[]
    for rep in range(1,11):
        a=read_candidates(root/'primary',rep)
        b=read_candidates(root/'background_sensitivity',rep)
        for name in sorted(a):
            assert a[name].index.equals(b[name].index) and a[name].columns.equals(b[name].columns)
            x=a[name].to_numpy(float);y=b[name].to_numpy(float)
            assert np.isfinite(x).all() and np.isfinite(y).all()
            assert np.allclose(x,y,atol=1e-12,rtol=1e-12),f'Changed candidate measurements: {rep}/{name}'
            rows.append(dict(repetition=rep,matrix=name,candidate_transcripts=60,samples=350,
                max_absolute_difference=float(np.max(np.abs(x-y))),within_1e_minus12_tolerance=True))
    out=root/'reproducibility';out.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(out/'background_candidate_matrix_validation.tsv',sep='\t',index=False,float_format='%.15g')
    result=dict(pass_all=True,paired_repetitions=10,matrix_pairs=len(rows),
        transcript_sample_values_compared=len(rows)*60*350,
        full_selected_member_sha256_verified=True,
        max_absolute_difference=max(r['max_absolute_difference'] for r in rows))
    (out/'BACKGROUND_CANDIDATE_VALIDATION.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);a=p.parse_args();run(a.root)
