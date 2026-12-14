"""Use final corrected results without relying on a previous revision directory.

verify: read-only SHA-256 verification (standard library only).
aggregate: re-create summaries from packaged final branch results in a new directory.
rerun-brca: reproduce only the five BRCA models using supplied cached inputs.
"""
from pathlib import Path
import argparse,csv,hashlib,json,os,shutil,sys

ROOT=Path(__file__).resolve().parents[1]

def verify():
 manifest=json.loads((ROOT/'SHA256.json').read_text(encoding='utf8'))
 failures=[]
 for name,expected in manifest.items():
  p=ROOT/name
  if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=expected:failures.append(name)
 if failures:raise RuntimeError('Missing or changed packaged files: '+', '.join(failures))
 with (ROOT/'results/axis_results.tsv').open(encoding='utf8',newline='') as f:axes=list(csv.DictReader(f,delimiter='\t'))
 assert len(axes)==6664 and sum(r['key']=='brca' for r in axes)==407
 assert sum(r['key']=='brca' and r['M0']=='L_to_E' for r in axes)==252
 print(json.dumps({'status':'passed','files_verified':len(manifest),'axes':len(axes),'BRCA_original_axes':407,'BRCA_M0_L_to_E':252},indent=2))

def main():
 p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
 p.add_argument('task',choices=['verify','aggregate','rerun-brca'])
 p.add_argument('--output-dir',type=Path,help='A new, non-existing output directory. Packaged results are never overwritten.')
 p.add_argument('--cache-dir',type=Path,help='Existing original cache containing brca.expr.npz, brca.geno.npz, brca.cov.tsv, tcga.cna.tsv.gz, tcga.extra.tsv and tcga.subtypes.tsv.')
 p.add_argument('--python-deps',type=Path,help='Optional directory of the original pinned Python packages.')
 p.add_argument('--rscript',type=Path,help='Rscript executable; required for rerun-brca if not on PATH.')
 p.add_argument('--r-library',type=Path,help='R library containing bnlearn 5.2.1; optional when installed in the default R library.')
 args=p.parse_args()
 if args.task=='verify':verify();return
 if args.output_dir is None:p.error('--output-dir is required for analysis or aggregation')
 out=args.output_dir.resolve()
 if out.exists():p.error('--output-dir must not already exist; original and packaged results are preserved')
 if args.python_deps:sys.path.insert(0,str(args.python_deps.resolve()))
 if args.task=='rerun-brca':
  if args.cache_dir is None:p.error('--cache-dir is required to rerun BRCA')
  cache=args.cache_dir.resolve()
  for name in ['brca.expr.npz','brca.geno.npz','brca.cov.tsv','tcga.cna.tsv.gz','tcga.extra.tsv','tcga.subtypes.tsv']:
   if not (cache/name).is_file():p.error('Missing input: '+str(cache/name))
  rscript=args.rscript or shutil.which('Rscript')
  if rscript is None or not Path(rscript).is_file():p.error('Provide a valid --rscript executable')
  os.environ['CONFOUND_RSCRIPT']=str(rscript)
  if args.r_library:os.environ['CONFOUND_R_LIBRARY']=str(args.r_library.resolve())
 import pandas as pd,numpy as np
 import prepare
 out.mkdir(parents=True)
 shutil.copytree(ROOT/'results',out/'results')
 (out/'cache').mkdir()
 prepare.RES=out/'results';prepare.CACHE=out/'cache'
 import infer
 if args.task=='rerun-brca':
  # The packaged final results remain unchanged. Only the fresh run's BRCA files are removed.
  for f in (out/'results').glob('brca.*'):
   if f.is_file():f.unlink()
  for name in ['brca.expr.npz','brca.geno.npz','brca.cov.tsv']:shutil.copy2(cache/name,out/'cache'/name)
  cv=pd.read_csv(out/'cache/brca.cov.tsv',sep='\t',index_col=0,keep_default_na=False)
  age=pd.to_numeric(cv.Age,errors='coerce')
  invalid=(cv.Age.astype(str).str.strip()!='')&age.isna()
  if invalid.any():raise ValueError('Nonblank invalid Age value; inspect the covariate input')
  c=infer.design(cv,continuous_age=True)
  assert np.array_equal(np.isfinite(c).all(1),age.notna().to_numpy())
  audit={'Age_is_continuous':True,'original_INT_cohort_size':len(cv),'missing_Age_excluded':int(age.isna().sum()),'covariate_design_columns_including_intercept':c.shape[1]}
  (out/'age_encoding_check.json').write_text(json.dumps(audit,indent=2),encoding='utf8')
  axes=pd.read_csv(out/'results/original_axes.tsv',sep='\t');trios=pd.read_csv(out/'results/original_trios.tsv',sep='\t')
  cna=pd.read_csv(cache/'tcga.cna.tsv.gz',sep='\t',index_col=0)
  extra=pd.read_csv(cache/'tcga.extra.tsv',sep='\t',index_col=0)
  sub=pd.read_csv(cache/'tcga.subtypes.tsv',sep='\t',index_col=0).iloc[:,0]
  infer.run('brca',axes[axes.key=='brca'],trios[trios.key=='brca'],cna,extra,sub)
 import summarize
 summarize.main()
 print('Completed; outputs:',out/'results')

if __name__=='__main__':main()
