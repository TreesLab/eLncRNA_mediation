"""Resume-safe execution with lossless, byte-verified per-replicate archives."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import argparse,gzip,hashlib,json,os,shutil,subprocess,tarfile,time
import numpy as np
import pandas as pd
from bench.cli import execute,preflight
from bench.common import sha,tsv
from bench.checkpoints import fingerprint
from bench.reviewer_benchmark import configuration,collect,aggregate,study_plan,REPETITIONS,METHODS

OUT=Path('/deliver');SCRATCH=Path('/scratch')

def inspect_dataset(path):
    assert (path/'DATASET_COMPLETED.json').is_file()
    truth=pd.read_csv(path/'data/ground_truth.tsv',sep='\t')
    assert len(truth)==130 and truth.groupby('case').size().eq(10).all()
    pred=pd.read_csv(path/'qtl_0.05/pct_0.05/five_method_predictions.tsv',sep='\t')
    assert set(pred.method)==set(METHODS)
    universe=set(zip(truth.eLncRNA,truth.eGene))
    assert all(set(zip(p.eLncRNA,p.eGene))==universe for _,p in pred.groupby('method'))
    nperm=0;pct=0.
    for branch in ['A','B']:
        q=path/'qtl_0.05'
        expected={f'{branch}.trans.permutation.{seed}.hits.txt.gz.completed.json' for seed in range(1,101)}
        assert {p.name for p in q.glob(f'{branch}.trans.permutation.*.hits.txt.gz.completed.json')}==expected
        detail=json.loads((q/f'{branch}.trans.fdr_evaluation.json').read_text())
        with gzip.open(q/f'{branch}.trans.fdr_by_seed.npy.gz','rb') as f:matrix=np.load(f,allow_pickle=False)
        assert detail['permutation_seeds']==100 and matrix.shape==(detail['evaluated_prefix_rows'],100)
        nperm+=100
        comparison=q/f'{branch}.pct_backend_comparison.tsv'
        if comparison.exists():
            v=pd.read_csv(comparison,sep='\t').partial_p_abs_difference
            if len(v):pct=max(pct,float(v.max()))
    assert pct<1e-10
    return dict(pass_all=True,candidate_pairs=130,methods=5,same_candidate_universe=True,
        trans_permutation_runs=nperm,max_python_vs_ppcor_partial_p_difference=pct)

def one(rep):
    start=time.time();stem=f'rep{rep:03d}'
    c=configuration(rep);signature=fingerprint(c)
    marker=OUT/'raw/archive_index'/f'{stem}.json'
    metrics=OUT/'replicate_metrics'/f'{stem}.tsv';cal=OUT/'replicate_metrics'/f'{stem}.qtl.tsv'
    if marker.exists():
        record=json.loads(marker.read_text());archive=OUT/record['archive']
        assert record['analytical_signature']==signature and record['all_members_verified']
        assert archive.stat().st_size==record['archive_bytes']
        assert sha(metrics)==record['replicate_metrics_sha256'] and sha(cal)==record['qtl_metrics_sha256']
        return rep
    path=SCRATCH/'runs'/stem
    if shutil.disk_usage(SCRATCH).free<12*1024**3:raise RuntimeError('Scratch has less than 12 GiB free; partial results retained')
    execute(c,path)
    record = archive_dataset(path, rep, signature, start)
    allowed=(SCRATCH/'runs').resolve();resolved=path.resolve()
    if not resolved.is_relative_to(allowed) or resolved==allowed or resolved.name!=stem:raise RuntimeError('Unsafe scratch cleanup target')
    shutil.rmtree(resolved)
    print(json.dumps(dict(event='archive_verified',replicate=rep,seconds=record['elapsed_seconds'],
        archive_bytes=record['archive_bytes'],members=len(record['files_sha256']))),flush=True)
    return rep


def archive_dataset(path, rep, signature, start):
    """Verify and publish a scored dataset without removing its working files."""
    stem = f'rep{rep:03d}'
    marker = OUT / 'raw/archive_index' / f'{stem}.json'
    metrics = OUT / 'replicate_metrics' / f'{stem}.tsv'
    cal = OUT / 'replicate_metrics' / f'{stem}.qtl.tsv'
    counts,qtl=collect(path,rep)
    validation=inspect_dataset(path)
    hashes={str(p.relative_to(path)):sha(p) for p in sorted(path.rglob('*')) if p.is_file()}
    folder=OUT/'raw/archives';folder.mkdir(parents=True,exist_ok=True)
    archive=folder/f'{stem}.tar.zst';temp=archive.with_suffix('.zst.partial')
    compress=subprocess.Popen(['zstd','-3','-T1','-q','-f','-o',str(temp)],stdin=subprocess.PIPE)
    try:
        with tarfile.open(fileobj=compress.stdin,mode='w|',dereference=True) as tar:tar.add(path,arcname=stem)
        compress.stdin.close()
        if compress.wait()!=0:raise RuntimeError('Archive compression failed')
    except BaseException:compress.kill();raise
    decoder=subprocess.Popen(['zstd','-d','-q','-c',str(temp)],stdout=subprocess.PIPE)
    restored={}
    with tarfile.open(fileobj=decoder.stdout,mode='r|') as tar:
        for member in tar:
            if member.isfile():
                digest=hashlib.sha256();stream=tar.extractfile(member)
                for block in iter(lambda:stream.read(1024*1024),b''):digest.update(block)
                restored[str(Path(member.name).relative_to(stem))]=digest.hexdigest()
    decoder.stdout.close()
    if decoder.wait()!=0 or restored!=hashes:raise RuntimeError('Exact archive verification failed; native originals preserved')
    os.replace(temp,archive)
    tsv(counts,metrics);tsv(qtl,cal)
    record=dict(replicate=rep,analytical_signature=signature,archive=str(archive.relative_to(OUT)),
        archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,all_members_verified=True,
        files_sha256=hashes,validation=validation,replicate_metrics_sha256=sha(metrics),
        qtl_metrics_sha256=sha(cal),elapsed_seconds=time.time()-start)
    marker.parent.mkdir(parents=True,exist_ok=True)
    tmp=marker.with_suffix('.json.partial');tmp.write_text(json.dumps(record,indent=2));os.replace(tmp,marker)
    return record

def finalize():
    parts=[pd.read_csv(OUT/'replicate_metrics'/f'rep{rep:03d}.tsv',sep='\t') for rep in range(1,REPETITIONS+1)]
    reps=pd.concat(parts,ignore_index=True).sort_values(['repetition','case','method']).reset_index(drop=True)
    assert len(reps)==100*13*5
    target=OUT/'results';target.mkdir(exist_ok=True)
    tsv(reps,target/'replicate_results.tsv')
    calibration=pd.concat([pd.read_csv(OUT/'replicate_metrics'/f'rep{rep:03d}.qtl.tsv',sep='\t') for rep in range(1,101)],ignore_index=True)
    assert len(calibration)==100*13*2
    tsv(calibration,target/'qtl_detection_replicates.tsv')
    stats,totals=aggregate(reps)
    tsv(stats,target/'statistics.tsv');tsv(totals,target/'counts.tsv')
    before={n:sha(target/n) for n in ['statistics.tsv','counts.tsv']}
    stats2,totals2=aggregate(reps)
    tsv(stats2,target/'statistics.tsv');tsv(totals2,target/'counts.tsv')
    assert before=={n:sha(target/n) for n in before}
    report=dict(pass_all=True,ordered_biological_replicates=100,repeat_aggregation_exact=True,files_sha256=before)
    (OUT/'AGGREGATION_VERIFIED.json').write_text(json.dumps(report,indent=2))
    return report

def prepare_study():
    """Check the frozen design and tools before processing datasets."""
    OUT.mkdir(parents=True,exist_ok=True);SCRATCH.mkdir(parents=True,exist_ok=True)
    plan=study_plan();plan['reference_sha256']=sha('/reference/reference.GRCh38.vcf.gz')
    frozen=OUT/'STUDY_PLAN.json'
    if frozen.exists():assert json.loads(frozen.read_text())==json.loads(json.dumps(plan)),'Frozen design changed'
    else:frozen.write_text(json.dumps(plan,indent=2))
    if not preflight(OUT/'reproducibility/environment'):raise RuntimeError('Pinned analysis tools unavailable')


def finish_study():
    """Publish the aggregate results and final completion record."""
    verification=finalize()
    (OUT/'RUN_COMPLETED.json').write_text(json.dumps(dict(completed_replicates=100,completed_datasets=100,
        candidate_pair_observations_per_method=13000,methods=5,verified_archives=100,aggregation=verification),indent=2))
    print('ALL_ANALYSES_COMPLETED',flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=6);p.add_argument('--profile-only',action='store_true');a=p.parse_args()
    prepare_study()
    if a.profile_only:
        one(1)
        record=json.loads((OUT/'raw/archive_index/rep001.json').read_text())
        (OUT/'PROFILE_COMPLETED.json').write_text(json.dumps(dict(repetition=1,seconds=record['elapsed_seconds'],archive_bytes=record['archive_bytes'],not_additional_independent_evidence=True),indent=2))
        print(json.dumps(dict(profile_complete=True,seconds=record['elapsed_seconds'],archive_bytes=record['archive_bytes'])),flush=True)
        return
    (OUT/'EXECUTION_MODE.json').write_text(json.dumps(dict(workers=a.workers,trans_workers_per_dataset=2,
        mode='Native Linux scratch; byte-exact verified archives on D',statistical_configuration_unchanged=True),indent=2))
    completed=0
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        futures=[pool.submit(one,rep) for rep in range(1,REPETITIONS+1)]
        for future in as_completed(futures):
            rep=future.result();completed+=1
            pd.DataFrame([dict(completed_replicates=completed,planned_replicates=REPETITIONS)]).to_csv(OUT/'progress.tsv',sep='\t',index=False)
            print(json.dumps(dict(event='completed_replicate',replicate=rep,completed=completed,total=REPETITIONS)),flush=True)
    finish_study()

if __name__=='__main__':main()
