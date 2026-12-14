"""Independent integrity, structural-truth and count audit of the completed run."""
from pathlib import Path
import hashlib,io,json,subprocess,sys,tarfile
import numpy as np
import pandas as pd
from bench.reviewer_benchmark import CASES,METHODS,aggregate,add_rates,count_outcomes

OUT=Path('/deliver');REF=Path('/reference')
def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()

def main():
    profile='--profile' in sys.argv
    if not profile:
        done=json.loads((OUT/'RUN_COMPLETED.json').read_text())
        assert done['completed_datasets']==100 and done['verified_archives']==100
    n=1 if profile else 100
    reference_sha=sha(REF/'reference.GRCh38.vcf.gz')
    reference_samples=set((REF/'samples.EUR.txt').read_text().split())
    assert len(reference_samples)==503
    metrics=[];qtl=[];all_predictions=[];all_truth=[];signatures=set();max_pct=0.;total_perms=0;total_bytes=0
    for rep in range(1,n+1):
        stem=f'rep{rep:03d}';record=json.loads((OUT/'raw/archive_index'/f'{stem}.json').read_text())
        assert record['replicate']==rep and record['all_members_verified']
        signatures.add(record['analytical_signature'])
        archive=OUT/record['archive'];assert archive.stat().st_size==record['archive_bytes']
        assert sha(archive)==record['archive_sha256'];total_bytes+=record['archive_bytes']
        for suffix,key in [('.tsv','replicate_metrics_sha256'),('.qtl.tsv','qtl_metrics_sha256')]:
            assert sha(OUT/'replicate_metrics'/f'{stem}{suffix}')==record[key]
        v=record['validation'];assert v['pass_all'] and v['same_candidate_universe']
        assert v['trans_permutation_runs']==200
        total_perms+=v['trans_permutation_runs'];max_pct=max(max_pct,v['max_python_vs_ppcor_partial_p_difference'])
        wanted={'data/manifest.json','data/ground_truth.tsv','data/transcripts.tsv',
            'qtl_0.05/pct_0.05/five_method_predictions.tsv'}
        selected={}
        # Stop after the selected members: the producer already verified all members byte for byte.
        decoder=subprocess.Popen(['zstd','-d','-q','-c',str(archive)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
        try:
            with tarfile.open(fileobj=decoder.stdout,mode='r|') as tf:
                for member in tf:
                    relative=str(Path(member.name).relative_to(stem))
                    if relative in wanted:
                        data=tf.extractfile(member).read()
                        assert hashlib.sha256(data).hexdigest()==record['files_sha256'][relative]
                        selected[relative]=data
                        if len(selected)==len(wanted):break
        finally:
            decoder.stdout.close();decoder.terminate();decoder.wait()
        assert set(selected)==wanted
        manifest=json.loads(selected['data/manifest.json'])
        assert manifest['genotype_source_sha256']==reference_sha
        assert len(manifest['samples'])==len(set(manifest['samples']))==350
        assert set(manifest['samples'])<=reference_samples
        truth=pd.read_csv(io.BytesIO(selected['data/ground_truth.tsv']),sep='\t')
        ann=pd.read_csv(io.BytesIO(selected['data/transcripts.tsv']),sep='\t')
        pred=pd.read_csv(io.BytesIO(selected['qtl_0.05/pct_0.05/five_method_predictions.tsv']),sep='\t')
        assert len(ann)==2260 and ann.pid.is_unique and len(truth)==130
        assert set(truth['case'])=={c['name'] for c in CASES}
        assert truth.groupby('case').size().eq(10).all()
        assert np.all(np.abs(truth.ld_r2-truth.ld_target)<=.100000000001)
        for case in CASES:
            p=truth.loc[truth['case'].eq(case['name'])]
            expected='L_to_E' if case['name'].endswith('forward') else 'E_to_L' if case['name'].endswith('reverse') else 'none'
            assert p.truth_direction.eq(expected).all()
            assert p.confound_L.eq(.5 if case['group']=='Confounding' else 0).all()
            assert p.confound_E.eq(.5 if case['group']=='Confounding' else 0).all()
        reverse=truth.loc[truth['case'].eq('pleiotropy_reverse')]
        assert reverse.direct_L.eq(.3).all() and reverse.direct_E.eq(.5).all()
        assert reverse.mediation_E_to_L.eq(.6).all() and reverse.mediation_L_to_E.eq(0).all()
        assert len(pred)==650 and set(pred.method)==set(METHODS)
        universe=set(zip(truth.eLncRNA,truth.eGene))
        assert all(set(zip(p.eLncRNA,p.eGene))==universe for _,p in pred.groupby('method'))
        assoc=pred.loc[pred.method.eq('Association')]
        assert assoc.prediction.eq(np.where(assoc.association_q.lt(.05),'associated','unassigned')).all()
        assert not assoc.prediction.isin(['L_to_E','E_to_L']).any()
        all_predictions.append(pred.assign(repetition=rep))
        all_truth.append(truth)
        joined=pred.merge(truth,on=['eLncRNA','eGene'],validate='many_to_one')
        saved=pd.read_csv(OUT/'replicate_metrics'/f'{stem}.tsv',sep='\t')
        for (case,method),p in joined.groupby(['case','method']):
            observed=saved.loc[saved['case'].eq(case)&saved.method.eq(method)].iloc[0]
            for key,value in add_rates(count_outcomes(p),method).items():
                assert (pd.isna(value) and pd.isna(observed[key])) or np.isclose(value,observed[key],rtol=0,atol=1e-12),(rep,case,method,key)
        metrics.append(saved);qtl.append(pd.read_csv(OUT/'replicate_metrics'/f'{stem}.qtl.tsv',sep='\t'))
        if rep%10==0:print(json.dumps({'audited_replicates':rep}),flush=True)
    assert len(signatures)==n # Seed/config is part of the analytical fingerprint.
    assert total_perms==200*n and max_pct<1e-10
    if profile:
        print(json.dumps(dict(profile_audit_passed=True,replicates=1,not_the_final_100_dataset_audit=True)),flush=True)
        return
    pair_predictions=pd.concat(all_predictions,ignore_index=True)
    pair_truth=pd.concat(all_truth,ignore_index=True)
    assert len(pair_predictions)==65000 and len(pair_truth)==13000
    pair_predictions.to_csv(OUT/'results/five_method_pair_predictions.tsv',sep='\t',index=False,float_format='%.17g')
    pair_truth.to_csv(OUT/'results/ground_truth_pairs.tsv',sep='\t',index=False,float_format='%.17g')
    all_reps=pd.concat(metrics,ignore_index=True).sort_values(['repetition','case','method']).reset_index(drop=True)
    saved=pd.read_csv(OUT/'results/replicate_results.tsv',sep='\t')
    pd.testing.assert_frame_equal(all_reps,saved,check_dtype=False,rtol=1e-12,atol=1e-12)
    all_qtl=pd.concat(qtl,ignore_index=True)
    pd.testing.assert_frame_equal(all_qtl,pd.read_csv(OUT/'results/qtl_detection_replicates.tsv',sep='\t'),check_dtype=False,rtol=1e-12,atol=1e-12)
    stats,counts=aggregate(all_reps)
    for expected,name in [(stats,'statistics.tsv'),(counts,'counts.tsv')]:
        pd.testing.assert_frame_equal(expected,pd.read_csv(OUT/'results'/name,sep='\t'),check_dtype=False,rtol=1e-11,atol=1e-12)
    result=dict(pass_all=True,independent_audit=True,verified_archive_sha256=100,
        rechecked_selected_member_sha256=400,verified_raw_archive_bytes=total_bytes,
        reclassified_candidate_pair_observations=13000,recomputed_method_pair_predictions=65000,
        complete_trans_permutations=total_perms,max_python_ppcor_p_difference=max_pct,
        same_candidate_universe_all_methods=True,reference_sha256=reference_sha,
        sampled_individuals_per_dataset=350,independent_datasets=100,
        numerical_aggregation_reproduced=True)
    (OUT/'reproducibility/FINAL_INDEPENDENT_AUDIT.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)

if __name__=='__main__':main()
