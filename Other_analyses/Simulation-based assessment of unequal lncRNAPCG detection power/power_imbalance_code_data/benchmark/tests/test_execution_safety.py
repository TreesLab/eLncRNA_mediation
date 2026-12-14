import json
import threading
import time
import pandas as pd
from bench import qtl
from bench.checkpoints import complete,restore

def test_parallel_permutations_keep_all_original_seeds_and_order(tmp_path,monkeypatch):
    seen=[]; lock=threading.Lock()
    def fake(args,log,output):
        seed=args[args.index('--seed')+1]
        time.sleep(.001*(seed%3))
        with lock: seen.append(seed)
        assert str(seed) in str(log)
    monkeypatch.setattr(qtl,'reuse_or_run',fake)
    serial=qtl.run_trans_permutations(['QTLtools','trans'],tmp_path,'A',1)
    assert seen==list(range(1,101))
    seen.clear()
    parallel=qtl.run_trans_permutations(['QTLtools','trans'],tmp_path,'A',4)
    assert sorted(seen)==list(range(1,101))
    assert serial==parallel and len(set(parallel))==100

def test_command_checkpoint_invalidates_changed_input(tmp_path,monkeypatch):
    source=tmp_path/'input.vcf'; source.write_text('AAA')
    output=tmp_path/'out'; calls=[]
    def fake(args,log):
        calls.append(args); output.write_text('result')
    monkeypatch.setattr(qtl,'run',fake)
    args=['QTLtools','trans','--vcf',source,'--out',output]
    qtl.reuse_or_run(args,tmp_path/'log',output)
    qtl.reuse_or_run(args,tmp_path/'log',output)
    assert len(calls)==1
    source.write_text('changed input')
    qtl.reuse_or_run(args,tmp_path/'log',output)
    assert len(calls)==2

def test_dataset_resume_rejects_modified_metrics_and_config(tmp_path):
    table=pd.DataFrame({'method':['Full'],'fdp':[.2]})
    complete(tmp_path,'config_and_source_A',table)
    pd.testing.assert_frame_equal(restore(tmp_path,'config_and_source_A'),table)
    assert restore(tmp_path,'config_and_source_B') is None
    (tmp_path/'dataset_metrics.tsv').write_text('method\tfdp\nFull\t0\n')
    assert restore(tmp_path,'config_and_source_A') is None

def test_vcf_filter_checkpoint_hashes_referenced_snp_list(tmp_path,monkeypatch):
    vcf=tmp_path/'input.vcf'; vcf.write_text('fixed genotypes')
    ids=tmp_path/'ids.txt';ids.write_text('SNP_A\n')
    out=tmp_path/'subset.vcf';calls=[]
    def fake(args,log):
        calls.append(args);out.write_text(ids.read_text())
    monkeypatch.setattr(qtl,'run',fake)
    args=['bcftools','view',vcf,'-i',f'ID=@{ids}','-Ov','-o',out]
    qtl.reuse_or_run(args,tmp_path/'log',out)
    qtl.reuse_or_run(args,tmp_path/'log',out)
    assert len(calls)==1
    ids.write_text('SNP_B\n')
    qtl.reuse_or_run(args,tmp_path/'log',out)
    assert len(calls)==2 and out.read_text()=='SNP_B\n'
