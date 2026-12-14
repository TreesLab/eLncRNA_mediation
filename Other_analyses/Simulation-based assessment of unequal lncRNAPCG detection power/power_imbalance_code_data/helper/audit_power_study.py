from pathlib import Path
import json
import gzip
import hashlib
import numpy as np
import pandas as pd
import argparse
from audit_candidate_background import run as audit_candidate_background

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def audit(root):
    root=Path(root); primary=root/'primary'; bg=root/'background_sensitivity'
    if (primary/'archive_index').exists(): return audit_archives(root)
    rows=[]; pct_max=0.; datasets=0; permutations=0
    for stage,reps in [(primary,100),(bg,10)]:
        marker=json.loads((stage/'RUN_COMPLETED.json').read_text())
        assert marker['completed_repetitions']==reps
        for rep in range(1,reps+1):
            pair=stage/'runs'/f'rep{rep:03d}'
            verification=json.loads((pair/'PAIRING_VERIFIED.json').read_text())
            assert verification['all_paired_inputs_identical']
            names=['equal_reliability','lncRNA_lower_reliability','PCG_lower_reliability']
            for kind,unchanged in [('lncRNA','PCG_lower_reliability'),('protein_coding','lncRNA_lower_reliability')]:
                for suffix in ['cis.nominal.txt','cis.permutation.txt']:
                    a=pair/'equal_reliability/qtl_cis_cache'/f'{kind}.{suffix}'
                    b=pair/unchanged/'qtl_cis_cache'/f'{kind}.{suffix}'
                    assert sha(a)==sha(b),f'Unchanged-class cis statistics changed: {rep}/{kind}/{suffix}'
            for condition in names:
                q=pair/condition/'qtl_0.05'; data=pair/condition/'data'
                assert len(pd.read_csv(data/'candidates.tsv',sep='\t'))==30
                assert (pair/condition/'DATASET_COMPLETED.json').is_file()
                for branch in ['A','B']:
                    expected={f'{branch}.trans.permutation.{k}.hits.txt.gz.completed.json' for k in range(1,101)}
                    actual={p.name for p in q.glob(f'{branch}.trans.permutation.*.hits.txt.gz.completed.json')}
                    assert actual==expected
                    detail=json.loads((q/f'{branch}.trans.fdr_evaluation.json').read_text())
                    assert detail['permutation_seeds']==100
                    with gzip.open(q/f'{branch}.trans.fdr_by_seed.npy.gz','rb') as f: matrix=np.load(f,allow_pickle=False)
                    assert matrix.shape==(detail['evaluated_prefix_rows'],100)
                    comparison=q/f'{branch}.pct_backend_comparison.tsv'
                    if comparison.exists():
                        v=pd.read_csv(comparison,sep='\t').partial_p_abs_difference
                        if len(v): pct_max=max(pct_max,float(v.max()))
                    permutations+=100
                datasets+=1
            rows.append(dict(stage=stage.name,repetition=rep,paired_inputs=True,
                unchanged_class_cis_exact=True,permutation_seeds_verified=True))
    # Larger background must not silently alter candidate latent biology or observed measurements.
    for rep in range(1,11):
        for name in ['genotypes.vcf','ground_truth.tsv','covariates.tsv','candidates.tsv']:
            a=primary/'runs'/f'rep{rep:03d}'/'equal_reliability/data'/name
            b=bg/'runs'/f'rep{rep:03d}'/'equal_reliability/data'/name
            assert sha(a)==sha(b),f'Background comparison changed candidate input: {rep}/{name}'
    assert pct_max<1e-10,pct_max
    target=root/'reproducibility';target.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(target/'paired_validation.tsv',sep='\t',index=False)
    report=dict(pass_all=True,primary_paired_repetitions=100,background_paired_repetitions=10,
        completed_datasets=datasets,trans_permutation_runs_verified=permutations,
        candidate_pairs_per_dataset=30,unchanged_class_cis_exact=True,
        max_original_python_vs_R_ppcor_partial_p_difference=pct_max,
        background_candidate_genotypes_truth_covariates_identical=True,
        raw_integrity_note='All permutation gzip streams were read by FDR computation; audit verifies seed checkpoint sets and saved matrix shapes, without re-decompressing every raw hit file.')
    (target/'FINAL_VALIDATION.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report))

def audit_archives(root):
    stages={};rows=[];pct=0.;permutations=0;datasets=0
    for name,n in [('primary',100),('background_sensitivity',10)]:
        stage=root/name;completed=json.loads((stage/'RUN_COMPLETED.json').read_text())
        assert completed['completed_repetitions']==n
        records={}
        for rep in range(1,n+1):
            record=json.loads((stage/'archive_index'/f'rep{rep:03d}.json').read_text())
            assert record['all_members_verified'] and record['validation']['pass_all']
            p=stage/record['archive'];assert p.stat().st_size==record['archive_bytes']
            assert record['pairing']['all_paired_inputs_identical']
            assert record['validation']['unchanged_class_cis_exact']
            assert record['validation']['trans_permutation_runs']==600
            permutations+=600;datasets+=3
            pct=max(pct,record['validation']['max_python_vs_ppcor_partial_p_difference'])
            records[rep]=record
            rows.append(dict(stage=name,repetition=rep,paired_inputs=True,unchanged_class_cis_exact=True,
                all_original_file_bytes_verified_in_archive=True,archive_bytes=record['archive_bytes'],
                archive_sha256=record['archive_sha256']))
        stages[name]=records
        cal=pd.read_csv(stage/'power_calibration_replicates.tsv',sep='\t')
        impact=pd.read_csv(stage/'power_impact_replicates.tsv',sep='\t')
        assert len(cal)==24*n and len(impact)==63*n
        for kind,unchanged in [('lncRNA','PCG_lower_reliability'),('protein_coding','lncRNA_lower_reliability')]:
            subset=cal.loc[cal.kind.eq(kind)]
            a=subset.loc[subset.condition.eq('equal_reliability')].sort_values(['repetition','case'])
            b=subset.loc[subset.condition.eq(unchanged)].sort_values(['repetition','case'])
            assert np.array_equal(a.true_qtl_detected.to_numpy(),b.true_qtl_detected.to_numpy())
        summary=pd.read_csv(stage/'power_impact.tsv',sep='\t')
        assert summary.n_total_repetitions.eq(n).all()
    for rep in range(1,11):
        for filename in ['genotypes.vcf','ground_truth.tsv','covariates.tsv','candidates.tsv']:
            key=f'equal_reliability/data/{filename}'
            assert stages['primary'][rep]['files_sha256'][key]==stages['background_sensitivity'][rep]['files_sha256'][key]
    assert pct<1e-10
    candidate_check=audit_candidate_background(root)
    report=dict(pass_all=True,primary_paired_repetitions=100,background_paired_repetitions=10,
        completed_datasets=datasets,trans_permutation_runs_verified=permutations,
        all_archive_members_exact_bytes_verified_by_producer=True,unchanged_class_cis_exact=True,
        unchanged_class_qtl_detections_exact=True,max_original_python_vs_R_ppcor_partial_p_difference=pct,
        background_candidate_genotypes_truth_covariates_identical=True,
        background_candidate_expression_matrices_verified=candidate_check,
        note='Each archive was decompressed and every member SHA-256 compared with its native original before scratch cleanup; final audit checks recorded proofs and sizes without repeating that full I/O.')
    target=root/'reproducibility';target.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(target/'paired_validation.tsv',sep='\t',index=False)
    (target/'FINAL_VALIDATION.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);a=p.parse_args();audit(a.root)
