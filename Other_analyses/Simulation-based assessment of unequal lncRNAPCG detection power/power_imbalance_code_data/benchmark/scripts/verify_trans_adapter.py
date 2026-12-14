"""Numerically compare the finite-EOF adapter to original scripts on actual QTLtools outputs."""
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from bench.common import read_space,source_python

def verify(qdir,out):
    qdir,out=Path(qdir),Path(out); out.mkdir(parents=True,exist_ok=True); report=[]
    for branch in ['A','B']:
        nominal=qdir/f'{branch}.trans.sorted.txt.gz'
        if not nominal.exists(): continue
        rows=read_space(nominal,9)
        if not rows: continue
        pv=out/f'{branch}.nominal.p'; np.savetxt(pv,[float(r[6]) for r in rows])
        actual=np.loadtxt(qdir/f'{branch}.trans.fdr_by_seed.tsv',ndmin=2)
        outputs=[]; empty=0
        for k in range(1,101):
            vals=[float(r[6]) for r in read_space(qdir/f'{branch}.trans.permutation.{k}.hits.txt.gz',9)]
            if not vals:
                empty+=1
                assert np.all(actual[:,k-1]==0)
                dest=out/f'{branch}.fdr.{k}'; np.savetxt(dest,np.zeros(len(rows)))
            else:
                pp=out/f'{branch}.permuted.{k}.p'; np.savetxt(pp,vals)
                dest=out/f'{branch}.fdr.{k}'
                source_python('03_eQTLs_prediction','get_FDR_for_trans_nominal_hits.py',
                    [str(pv),str(pp)],[str(dest)],wildcards={'seed':k})
                assert np.allclose(np.loadtxt(dest,ndmin=1),actual[:,k-1],atol=1e-10,rtol=1e-9)
            outputs.append(str(dest))
        summary=out/f'{branch}.original.summary'; combined=out/f'{branch}.original.combined'
        try:
            source_python('03_eQTLs_prediction','summarize_all_FDRs_of_trans_nominal.py',
                          outputs,[str(summary),str(combined)])
            expected=int(summary.read_text().strip().split('\t')[1])
            observed=len(read_space(qdir/f'{branch}.trans.passed.txt',9))
            assert expected==observed
            status='original_rank_counts_and_stouffer_selection_match'
        except ValueError as e:
            # Original source reads past EOF if no early-stop row exists.
            if 'could not convert string to float' not in str(e): raise
            status='rank_counts_match; original_summary_EOF_defect_exposed'
        report.append(dict(branch=branch,n_nominal_hits=len(rows),n_permutations=100,
                           empty_permutations=empty,status=status))
    (out/'trans_source_parity.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report))
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--qdir',required=True); p.add_argument('--out',required=True)
    a=p.parse_args(); verify(a.qdir,a.out)
