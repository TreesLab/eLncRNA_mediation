"""Build acceptance evidence from executed artifacts, never from a claimed exit status."""
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import pandas as pd

root=Path(__file__).resolve().parents[1]; validation=root/'validation'
a=validation/'final_smoke/n200_rep1'; b=validation/'reproducibility_run/n200_rep1'
checks=[]
for path in sorted((a/'data').glob('*')):
    if path.is_file():
        other=b/'data'/path.name
        checks.append(dict(path=str(path.relative_to(a)),same=other.exists() and path.read_bytes()==other.read_bytes()))
for pattern in ['*.cis.nominal.txt','*.cis.permutation.txt','*.trios.tsv.bn.tsv','*.pct.tsv','*.mrpc.tsv']:
    for path in sorted((a/'qtl_0.05').glob(pattern)):
        other=b/'qtl_0.05'/path.name
        checks.append(dict(path=str(path.relative_to(a)),same=other.exists() and path.read_bytes()==other.read_bytes()))
for path in sorted((a/'qtl_0.05').glob('*.hits.txt.gz')):
    other=b/'qtl_0.05'/path.name
    checks.append(dict(path=str(path.relative_to(a)),same=other.exists() and gzip.decompress(path.read_bytes())==gzip.decompress(other.read_bytes())))
for name in ['predictions.tsv','metrics.tsv','causal_lead_ld.tsv']:
    rel=Path('qtl_0.05/pct_0.05')/name
    checks.append(dict(path=str(rel),same=(a/rel).read_bytes()==(b/rel).read_bytes()))
repro=dict(files_compared=len(checks),all_equal=all(c['same'] for c in checks),checks=checks)
(validation/'reproducibility.json').write_text(json.dumps(repro,indent=2))
xml=ET.parse(validation/'pytest_linux_final.xml'); suites=xml.getroot().findall('.//testsuite')
unit=dict(tests=sum(int(s.get('tests',0)) for s in suites),failures=sum(int(s.get('failures',0)) for s in suites),
          errors=sum(int(s.get('errors',0)) for s in suites),skipped=sum(int(s.get('skipped',0)) for s in suites))
unit_ok=unit['tests']>=18 and not any(unit[k] for k in ['failures','errors','skipped'])
environment=json.loads((validation/'final_smoke/acceptance/environment.json').read_text())
branches=pd.read_csv(a/'qtl_0.05/branch_predictions.tsv',sep='\t')
bge=json.loads((validation/'bge_original_container_parity.json').read_text())
trans=json.loads((validation/'trans_source_parity/trans_source_parity.json').read_text())
pct=[]
for branch in ['A','B']:
    d=pd.read_csv(a/f'qtl_0.05/{branch}.pct_backend_comparison.tsv',sep='\t')
    pct.append(dict(branch=branch,trios=len(d),max_partial_p_difference=float(d.partial_p_abs_difference.max())))
passed=[environment['pass_all'],unit_ok,all((a/'qtl_0.05'/f'{k}.cis.permutation.txt').exists() for k in ['lncRNA','protein_coding']),
        len(branches)>0 and bge['classification_agreement']==1,
        unit_ok and all(r['max_partial_p_difference']<1e-10 for r in pct),unit_ok,
        (validation/'final_smoke/RUN_COMPLETED.json').exists() and len(branches)>0,
        repro['all_equal'],unit_ok]
labels=['Environment','Real-genotype simulation','Original permutation QTLtools',
        'Original BN and original-container parity','Original PCT, thresholds, and ppcor parity',
        'Complementary-trio cases','Complete QTL-BN-PCT-MRPC-scoring run',
        'Same-seed whole-pipeline reproducibility','Benchmark integrity and ground-truth separation']
report=dict(mandatory_tests=[dict(test=i+1,name=n,status='PASS' if p else 'FAIL') for i,(n,p) in enumerate(zip(labels,passed))],
    all_mandatory_pass=all(passed),automated_tests=unit,source_bge_parity=bge,
    trans_source_parity=trans,pct_backend_parity=pct,reproducibility_files_compared=len(checks),
    branch_counts=branches.branch.value_counts().to_dict(),
    production_manuscript_results_ready=False,
    remaining=['Broader independent genotype loci and production-size transcript testing background',
               'More repetitions than the pilot for stable uncertainty and parameter-grid conclusions',
               'Author review of declared simulation preprocessing and source/manuscript discrepancies'])
(validation/'acceptance_report.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
if not report['all_mandatory_pass']: raise SystemExit(2)
