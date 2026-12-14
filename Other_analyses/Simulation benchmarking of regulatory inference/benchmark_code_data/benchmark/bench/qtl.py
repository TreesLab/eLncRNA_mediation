"""QTLtools 1.3.1 only; no replacement regression or BH cis discovery."""
import gzip
import functools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import combine_pvalues
from .common import ROOT, read_space, run, source_python,open_text,sha

@functools.lru_cache(maxsize=128)
def _input_sha_cached(path,size,mtime_ns):
    return sha(path)

def input_sha(path):
    p=Path(path); stat=p.stat()
    return _input_sha_cached(str(p.resolve()),stat.st_size,stat.st_mtime_ns)

def permutation_pvalues(path):
    with open_text(path) as f:
        return np.fromiter((float(r.split()[6]) for r in f if r.strip() and not r.startswith('#')),dtype=np.float64)

def run_trans_permutations(args,out,branch,workers=1):
    """Run exactly seeds 1..100, retaining deterministic seed order and individual logs."""
    from concurrent.futures import ThreadPoolExecutor
    if not 1<=workers<=16: raise ValueError('trans_workers must be between 1 and 16')
    out=Path(out)
    def one(k):
        pp=out/f'{branch}.trans.permutation.{k}'
        reuse_or_run(args+['--permute','--seed',k,'--out',pp],
                     out/f'{branch}.trans.permutation.{k}.log',str(pp)+'.hits.txt.gz')
        return str(pp)+'.hits.txt.gz'
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(one,range(1,101)))

def reuse_or_run(args,log,output):
    output=Path(output); marker=Path(str(output)+'.completed.json')
    import json
    serialized=[str(v) for v in args]
    def signature(command):
        result=[]; i=0
        while i<len(command):
            arg=command[i]
            if arg in ['--out','--log','-o']:
                i+=2; continue
            if arg in ['--vcf','--bed']:
                result.extend([arg,input_sha(command[i+1])]); i+=2; continue
            if arg.startswith('ID=@'):
                result.extend(['ID=@',input_sha(arg[4:])]); i+=1; continue
            if i and Path(arg).is_file(): result.append(input_sha(arg))
            else: result.append(arg)
            i+=1
        return result
    # Cache includes size and modification time, so changed inputs cannot reuse stale hashes.
    semantic=signature(serialized)
    if output.exists() and marker.exists():
        recorded=json.loads(marker.read_text())
        if recorded.get('signature')==semantic and recorded.get('bytes')==output.stat().st_size: return
        if 'signature' not in recorded:
            try:
                if signature(recorded['args'])==semantic and recorded.get('bytes')==output.stat().st_size: return
            except OSError: pass
    run(args,log)
    if not output.exists(): raise RuntimeError(f'Command did not produce {output}')
    marker.write_text(json.dumps(dict(args=serialized,signature=semantic,bytes=output.stat().st_size)))

def trans_fdr(nominal, permuted, alpha, presorted=False):
    """Original rank-count estimates and Stouffer/Fisher stopping rule, with finite EOF."""
    nominal=np.asarray(nominal,dtype=float)
    if not len(nominal):
        return np.empty((0,len(permuted))),0,[]
    if np.any(np.diff(nominal)<0): raise ValueError('Nominal hits must be sorted')
    fdr=np.column_stack([np.searchsorted(p if presorted else np.sort(p),nominal,side='right') /
                         np.arange(1,len(nominal)+1) for p in permuted])
    if len(permuted)!=100:
        raise ValueError('Original trans summary requires 100 independent permutation seeds')
    active=[True,True,True]; passed=0; rows=[]
    for values in fdr:
        v=values+1e-32
        fisher=combine_pvalues(v).pvalue
        stouffer=combine_pvalues(v,method='stouffer').pvalue
        sig=int(np.sum(v<alpha))
        if not fisher<alpha: active[0]=False
        if stouffer<alpha: passed+=1
        else: active[1]=False
        if sig<70: active[2]=False
        if not any(active): break
        rows.append([fisher,stouffer,sig])
    return fdr,passed,rows

def trans_fdr_adaptive(nominal,permuted,alpha):
    """Evaluate only the prefix read by the original stopping rule; all raw hits remain saved."""
    nominal=np.asarray(nominal,float)
    if not len(nominal): return trans_fdr(nominal,permuted,alpha)
    ordered=[np.sort(p) for p in permuted]
    limit=min(2048,len(nominal))
    while True:
        fdr,npassed,rows=trans_fdr(nominal[:limit],ordered,alpha,presorted=True)
        stopped=len(rows)<limit
        if stopped: return fdr[:len(rows)+1],npassed,rows
        if limit==len(nominal): return fdr,npassed,rows
        limit=min(len(nominal),limit*2)

def discover(data, out, config, alpha):
    data,out=Path(data),Path(out); out.mkdir(parents=True,exist_ok=True)
    log=out/'commands.log'; seed=config['simulation']['seed']; q=config['qtl']
    if q['cis_permutations']!=1000 or q['trans_permutations']!=100:
        raise ValueError('Original mapping requires cis=1000 and trans=100; no silent reduced-permutation run')
    vcf=out/'genotypes.vcf.gz'
    reuse_or_run(['bcftools','view','-Oz','-o',vcf,data/'genotypes.vcf'],log,vcf)
    run(['bcftools','index','-f','-t',vcf],log)
    cis={}
    for kind in ['lncRNA','protein_coding']:
        bed=out/f'{kind}.bed.gz'
        # subprocess stdout is binary for bgzip, never mixed with command logs.
        import subprocess
        with bed.open('wb') as f:
            subprocess.run(['bgzip','-c',str(data/f'{kind}.adjusted.bed')],stdout=f,check=True)
        run(['tabix','-f','-p','bed',bed],log)
        nominal=out/f'{kind}.cis.nominal.txt'; perm=out/f'{kind}.cis.permutation.txt'
        args=['QTLtools','cis','--vcf',vcf,'--bed',bed,'--window',q['cis_window'],'--seed',seed]
        # Alpha-independent original cis computations are reused only for the same dataset.
        shared=out.parent/'qtl_cis_cache'; shared.mkdir(exist_ok=True)
        import json,os,shutil
        key=dict(vcf_sha=sha(data/'genotypes.vcf'),bed_sha=sha(data/f'{kind}.adjusted.bed'),seed=seed,window=q['cis_window'])
        marker=shared/f'{kind}.input.json'
        if marker.exists() and json.loads(marker.read_text())!=key:
            raise ValueError('Cis cache inputs changed; use a new dataset output folder')
        marker.write_text(json.dumps(key))
        for target,mode in [(nominal,['--nominal','1','--std-err']),(perm,['--permute',1000])]:
            cached=shared/target.name
            completed=Path(str(cached)+'.completed.json')
            if not cached.exists() or not completed.exists():
                run(args+mode+['--out',cached],log)
                completed.write_text(json.dumps(dict(inputs=key,bytes=cached.stat().st_size)))
            if not target.exists():
                try: os.link(cached,target)
                except OSError: shutil.copyfile(cached,target)
        read_space(nominal,16)
        prefix=out/f'{kind}.cis.fdr'
        run(['Rscript',ROOT/'vendor/qtltools_1.3.1/qtltools_runFDR_cis.R',perm,alpha,prefix],log)
        significant=out/f'{kind}.cis.significant.txt'
        source_python('03_eQTLs_prediction','filter_nominal_cis_QTLs.py',
                      {'cisQTL':str(nominal),'threshold':str(prefix)+'.thresholds.txt'},[str(significant)])
        cis[kind]=significant
    trios={}
    for branch,kind,other in [('A','lncRNA','protein_coding'),('B','protein_coding','lncRNA')]:
        rows=read_space(cis[kind],16)
        trio=out/f'{branch}.trios.tsv'
        if not rows:
            _empty_trios(trio); trios[branch]=trio; continue
        snps=out/f'{branch}.snps.txt'; snps.write_text('\n'.join(sorted({r[7] for r in rows}))+'\n')
        reduced=out/f'{branch}.vcf'
        # Preserve the identical reduced VCF on resume. Regenerating it inserts a
        # fresh bcftools Date header and needlessly invalidates all 100 trans caches.
        reuse_or_run(['bcftools','view',vcf,'-i',f'ID=@{snps}','-Ov','-o',reduced],log,reduced)
        prefix=out/f'{branch}.trans.nominal'
        args=['QTLtools','trans','--vcf',reduced,'--bed',out/f'{other}.bed.gz',
              '--threshold',q['trans_nominal_threshold'],'--window',1]
        reuse_or_run(args+['--nominal','--seed',seed,'--out',prefix],log,str(prefix)+'.hits.txt.gz')
        sorted_hits=out/f'{branch}.trans.sorted.txt.gz'
        pfile=out/f'{branch}.trans.sorted.p_values.txt'
        with gzip.open(str(prefix)+'.hits.txt.gz','rt') as f: nonempty=bool(f.readline())
        if nonempty:
            # Use the original pandas/NumPy quicksort, including its original tie order.
            source_python('03_eQTLs_prediction','sort_trans_nominal_hits_by_pvalue.py',
                [str(prefix)+'.hits.txt.gz'],[str(sorted_hits),str(pfile)])
            nominal_p=np.loadtxt(pfile,ndmin=1)
        else:
            with gzip.open(sorted_hits,'wt'): pass
            pfile.write_text(''); nominal_p=np.empty(0)
        # Each QTLtools trans --permute permutes the full expression matrix once.
        # Seeds and output order are fixed independently of scheduling. Each subprocess
        # has its own log, avoiding interleaved writes to the source command log.
        paths=run_trans_permutations(args,out,branch,int(q.get('trans_workers',1)))
        permuted=[permutation_pvalues(p) for p in paths]
        routine=trans_fdr_adaptive if q.get('adaptive_fdr_prefix',False) else trans_fdr
        fdr,npassed,combined=routine(nominal_p,permuted,alpha)
        import json
        (out/f'{branch}.trans.fdr_evaluation.json').write_text(json.dumps(dict(
            nominal_hits_total=len(nominal_p),evaluated_prefix_rows=len(fdr),
            source_stopping_rule_preserved=True,permutation_seeds=100,passed_prefix_rows=npassed)))
        if q.get('fdr_matrix_format')=='npy_gz':
            with gzip.open(out/f'{branch}.trans.fdr_by_seed.npy.gz','wb',compresslevel=1) as f:
                np.save(f,fdr,allow_pickle=False)
        elif q.get('compress_fdr_matrix',False):
            with gzip.open(out/f'{branch}.trans.fdr_by_seed.tsv.gz','wt',compresslevel=1) as f:
                np.savetxt(f,fdr,delimiter='\t')
        else: np.savetxt(out/f'{branch}.trans.fdr_by_seed.tsv',fdr,delimiter='\t')
        pd.DataFrame(combined,columns=['fisher','stouffer','sig_count']).to_csv(
            out/f'{branch}.trans.combined.tsv',sep='\t',index=False)
        passed=out/f'{branch}.trans.passed.txt'
        with gzip.open(sorted_hits,'rt') as f,passed.open('w') as g:
            for _ in range(npassed): g.write(next(f))
        if not npassed:
            _empty_trios(trio); trios[branch]=trio; continue
        all_trios=out/f'{branch}.all_trios.tsv'
        source_python('04_get_trios','get_trios.py',[str(cis[kind]),str(passed)],[str(all_trios)])
        source_python('04_get_trios','get_top_variant_trios.py',[str(all_trios)],[str(trio)])
        trios[branch]=trio
    return trios,cis

def _empty_trios(path):
    pd.DataFrame(columns=['var_id','phe_id_cis','phe_id_trans']).to_csv(path,sep='\t',index=False)
