"""Same analytical code on Linux scratch, exact verified per-repetition archives on D."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,gzip,json,os,shutil,subprocess,tarfile,time
import numpy as np
import pandas as pd
from bench.power_study import one,configuration,CONDITIONS,finalize
from bench.checkpoints import fingerprint
from bench.common import sha
from bench.cli import preflight

def inspect_pair(pair):
    hashes={}; pct=0.; nperm=0
    for p in sorted(pair.rglob('*')):
        if p.is_file(): hashes[str(p.relative_to(pair))]=sha(p)
    for kind,other in [('lncRNA','PCG_lower_reliability'),('protein_coding','lncRNA_lower_reliability')]:
        for ext in ['cis.nominal.txt','cis.permutation.txt']:
            assert hashes[f'equal_reliability/qtl_cis_cache/{kind}.{ext}']==hashes[f'{other}/qtl_cis_cache/{kind}.{ext}']
    for condition in CONDITIONS:
        q=pair/condition/'qtl_0.05'
        assert len(pd.read_csv(pair/condition/'data/candidates.tsv',sep='\t'))==30
        for branch in ['A','B']:
            actual={p.name for p in q.glob(f'{branch}.trans.permutation.*.hits.txt.gz.completed.json')}
            assert actual=={f'{branch}.trans.permutation.{k}.hits.txt.gz.completed.json' for k in range(1,101)}
            detail=json.loads((q/f'{branch}.trans.fdr_evaluation.json').read_text())
            with gzip.open(q/f'{branch}.trans.fdr_by_seed.npy.gz','rb') as f: array=np.load(f,allow_pickle=False)
            assert array.shape==(detail['evaluated_prefix_rows'],100)
            nperm+=100
            f=q/f'{branch}.pct_backend_comparison.tsv'
            if f.exists():
                x=pd.read_csv(f,sep='\t').partial_p_abs_difference
                if len(x): pct=max(pct,float(x.max()))
    assert pct<1e-10
    return hashes,dict(pass_all=True,unchanged_class_cis_exact=True,trans_permutation_runs=nperm,
                      max_python_vs_ppcor_partial_p_difference=pct,paired_latent_verified=True)

def save_rep(deliver,native,rep,background):
    deliver,native=Path(deliver),Path(native)
    stem=f'rep{rep:03d}'; old=deliver/'runs'/stem; pair=native/'runs'/stem
    finished=deliver/'archive_index'/f'{stem}.json'
    datafolder=deliver/'replicate_metrics'; datafolder.mkdir(parents=True,exist_ok=True)
    names=['calibration','impact','audit']
    if finished.exists():
        record=json.loads(finished.read_text())
        archive=deliver/record['archive']
        signature=fingerprint(configuration(rep,'equal_reliability',background))
        if record['signature']!=signature: raise RuntimeError('Archived analytical code/config changed')
        if not archive.exists() or archive.stat().st_size!=record['archive_bytes']:
            raise RuntimeError('Archived output missing or size changed')
        return tuple(pd.read_csv(datafolder/f'{stem}.{name}.tsv',sep='\t') for name in names)
    native.mkdir(parents=True,exist_ok=True)
    if not pair.exists() and old.exists():
        print(json.dumps(dict(event='importing_completed_or_partial_native_inputs',stage=deliver.name,repetition=rep)),flush=True)
        pair.parent.mkdir(exist_ok=True)
        shutil.copytree(old,pair)
    values=one(native,rep,background)
    record = archive_pair(deliver, pair, rep, background, values)
    # Keep all source material until the producer has verified the archive.
    resolved=pair.resolve(); allowed=(native/'runs').resolve()
    if not resolved.is_relative_to(allowed) or resolved==allowed or resolved.name!=stem:
        raise RuntimeError('Unsafe scratch cleanup path')
    shutil.rmtree(resolved)
    print(json.dumps(dict(event='verified_archive_completed',stage=deliver.name,repetition=rep,
        bytes=record['archive_bytes'],files=len(record['files_sha256']))),flush=True)
    return values


def archive_pair(deliver, pair, rep, background, values):
    """Publish the three-condition archive and scores after checking every member."""
    stem = f'rep{rep:03d}'
    finished = deliver / 'archive_index' / f'{stem}.json'
    datafolder = deliver / 'replicate_metrics'
    datafolder.mkdir(parents=True, exist_ok=True)
    names = ['calibration', 'impact', 'audit']
    signature = fingerprint(configuration(rep, 'equal_reliability', background))
    checksums,validation=inspect_pair(pair)
    archives=deliver/'archives'; archives.mkdir(exist_ok=True)
    temp=archives/f'{stem}.tar.zst.partial'; archive=archives/f'{stem}.tar.zst'
    command=['zstd','-3','-T1','-q','-f','-o',str(temp)]
    process=subprocess.Popen(command,stdin=subprocess.PIPE)
    try:
        with tarfile.open(fileobj=process.stdin,mode='w|',dereference=True) as tar:
            tar.add(pair,arcname=stem)
        process.stdin.close()
        if process.wait()!=0: raise RuntimeError('Archive compression failed')
    except BaseException:
        process.kill();raise
    # Stream every archived member and compare its exact original bytes, including
    # compressed QTL outputs. Original file bytes are preserved, not regenerated.
    process=subprocess.Popen(['zstd','-d','-q','-c',str(temp)],stdout=subprocess.PIPE)
    restored={}
    import hashlib
    with tarfile.open(fileobj=process.stdout,mode='r|') as tar:
        for member in tar:
            if member.isfile():
                f=tar.extractfile(member); digest=hashlib.sha256()
                for chunk in iter(lambda:f.read(1024*1024),b''):digest.update(chunk)
                restored[str(Path(member.name).relative_to(stem))]=digest.hexdigest()
    process.stdout.close()
    if process.wait()!=0 or restored!=checksums:
        raise RuntimeError('Lossless archive verification failed; native originals retained')
    os.replace(temp,archive)
    for name,df in zip(names,values): df.to_csv(datafolder/f'{stem}.{name}.tsv',sep='\t',index=False)
    pairing=json.loads((pair/'PAIRING_VERIFIED.json').read_text())
    record=dict(signature=signature,archive=str(archive.relative_to(deliver)),
        archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,
        all_members_verified=True,files_sha256=checksums,validation=validation,pairing=pairing)
    finished.parent.mkdir(exist_ok=True)
    tmp=finished.with_suffix('.json.tmp');tmp.write_text(json.dumps(record,indent=2));os.replace(tmp,finished)
    return record

def main():
    p=argparse.ArgumentParser();p.add_argument('--stage',required=True)
    p.add_argument('--repetitions',type=int,required=True);p.add_argument('--workers',type=int,required=True)
    p.add_argument('--background',type=int,required=True);a=p.parse_args()
    deliver=Path('/deliver')/a.stage; native=Path('/power')/a.stage
    deliver.mkdir(parents=True,exist_ok=True)
    plan=json.loads((deliver/'STUDY_PLAN.json').read_text())
    assert plan['repetitions']==a.repetitions
    assert plan['configuration']==configuration(1,'equal_reliability',a.background)
    if not preflight(deliver/'validation_native'):raise RuntimeError('Environment preflight failed')
    (deliver/'EXECUTION_MODE.json').write_text(json.dumps(dict(mode='native Linux scratch with exact verified archives on D',
        same_statistical_configuration=True,raw_file_bytes_preserved=True,archive_format='tar.zst',
        actual_workers=a.workers,trans_workers_per_dataset=2,
        original_windows_runs_preserved=True),indent=2))
    results=[]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(save_rep,deliver,native,rep,a.background):rep for rep in range(1,a.repetitions+1)}
        for f in as_completed(futures):
            results.append(f.result())
            pd.DataFrame(dict(completed_repetitions=[len(results)],planned_repetitions=[a.repetitions])).to_csv(deliver/'progress.tsv',sep='\t',index=False)
    finalize(deliver,results)
    (deliver/'RUN_COMPLETED.json').write_text(json.dumps(dict(purpose=plan['purpose'],
        completed_repetitions=len(results),conditions=3,completed_datasets=3*len(results),
        verified_archives=len(results)),indent=2))

if __name__=='__main__':main()
