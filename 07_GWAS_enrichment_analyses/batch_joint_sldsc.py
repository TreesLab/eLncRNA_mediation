#!/usr/bin/env python3
"""Joint lncQTL/eQTL S-LDSC using the inputs behind Table S2 (Python 3 driver).

LDSC itself runs in a separately specified, compatible Python environment.
No new QTL selection, coordinate conversion, or LD-score estimation is performed.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

DEFAULT_ROOT = Path('/media/user/TCGA_gt/runs_LDSC')
DEFAULT_OUTPUT = Path(__file__).resolve().parents[1]/'output/joint_sldsc_baseline_v1.2_nominal_all'
VERSION = 'joint-nominal-baseline-v1.2-1'
KINDS = [('lncQTL','lncRNA'),('eQTL','protein_coding')]


def log(message):
    print(message,file=sys.stderr,flush=True)


def atomic_text(path, text):
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile('w',dir=path.parent,delete=False) as f:
        f.write(text)
        name = f.name
    os.replace(name,path)


def write_json(path, data):
    atomic_text(path,json.dumps(data,indent=2,allow_nan=False)+'\n')


def write_tsv(path, rows, fields=None):
    import io
    rows = list(rows)
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    f = io.StringIO()
    writer = csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore')
    writer.writeheader()
    writer.writerows(rows)
    atomic_text(path,f.getvalue())


def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def read_list(path):
    values = path.read_text().split()
    if not values or len(values)!=len(set(values)):
        raise ValueError(f'Empty list or duplicated entries: {path}')
    if any(not re.fullmatch(r'[A-Za-z0-9_.-]+',x) for x in values):
        raise ValueError(f'Unsafe identifier in {path}')
    return values


def fingerprint(path):
    st = path.stat()
    return dict(path=str(path.resolve()),bytes=st.st_size,mtime_ns=st.st_mtime_ns)


def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()


def open_text(path):
    return gzip.open(path,'rt') if str(path).endswith('.gz') else path.open()


def header(path):
    with open_text(path) as f:
        return next(f,'').split()


def numbers(path):
    values = [float(x) for x in path.read_text().split()]
    if not values or any(not math.isfinite(x) or x<0 for x in values):
        raise ValueError(f'Invalid SNP counts: {path}')
    return values


def prefix_files(prefix):
    return [Path(f'{prefix}{chrom}{ext}') for chrom in range(1,23)
            for ext in ['.l2.ldscore.gz','.annot.gz','.l2.M','.l2.M_5_50']]


def check_prefix(prefix, binary=False):
    paths = prefix_files(prefix)
    missing = [str(p) for p in paths if not p.is_file() or p.stat().st_size==0]
    if missing:
        raise ValueError('Missing/empty reference files: '+', '.join(missing[:5]))
    expected, names, total_common = None,None,0
    for chrom in range(1,23):
        stem = f'{prefix}{chrom}'
        columns = header(Path(stem+'.l2.ldscore.gz'))
        if columns[:3]!=['CHR','SNP','BP'] or len(columns)<4:
            raise ValueError(f'Unexpected LD score header: {stem}')
        if expected is not None and columns!=expected:
            raise ValueError(f'LD-score columns change across chromosomes: {prefix}')
        expected = columns
        names = columns[3:]
        for ext in ['.l2.M','.l2.M_5_50']:
            counts = numbers(Path(stem+ext))
            if len(counts)!=len(names):
                raise ValueError(f'SNP-count columns disagree with LD scores: {stem}{ext}')
            if ext=='.l2.M_5_50':
                total_common += sum(counts)
        annot_cols = [c for c in header(Path(stem+'.annot.gz')) if c not in ['CHR','SNP','BP','CM']]
        if len(annot_cols)!=len(names) or (binary and len(names)!=1):
            raise ValueError(f'Annotation/LD-score column count mismatch: {stem}')
    if total_common<=0:
        raise ValueError(f'No common annotated SNPs across autosomes: {prefix}')
    return names,[fingerprint(p) for p in paths]


def snp_digest(path):
    h = hashlib.sha256()
    count = 0
    with open_text(path) as f:
        columns = next(f).split()
        index = columns.index('SNP')
        for line in f:
            values = line.split()
            if len(values)!=len(columns):
                raise ValueError(f'Malformed reference row: {path}')
            h.update((values[index]+'\n').encode())
            count += 1
    return count,h.hexdigest()


def deep_reference_check(args):
    """Verify baseline annotation/BIM/frq order and cache LD-score SNP fingerprints."""
    references = {}
    for chrom in range(1,23):
        anno = Path(f'{args.baseline}{chrom}.annot.gz')
        count,signature = snp_digest(anno)
        frq = Path(f'{args.frq}{chrom}.frq')
        if snp_digest(frq)!=(count,signature):
            raise ValueError(f'Baseline annotation and frequency SNP order differ: chr{chrom}')
        bim = Path(f'{args.bfile}{chrom}.bim')
        h = hashlib.sha256()
        n = 0
        with bim.open() as f:
            for line in f:
                h.update((line.split()[1]+'\n').encode())
                n += 1
        if (n,h.hexdigest())!=(count,signature):
            raise ValueError(f'Baseline annotation and BIM SNP order differ: chr{chrom}')
        references[chrom] = dict(n_reference_snps=count,
            ld=snp_digest(Path(f'{args.baseline}{chrom}.l2.ldscore.gz')))
    return references


def deep_pair_check(prefixes, references):
    totals = dict(n_reference_snps=0,n_lncQTL=0,n_eQTL=0,n_overlap=0)
    for chrom in range(1,23):
        for prefix in prefixes:
            if snp_digest(Path(f'{prefix}{chrom}.l2.ldscore.gz'))!=references[chrom]['ld']:
                raise ValueError(f'QTL/baseline LD-score SNP order differs: {prefix}{chrom}')
        paths = [Path(f'{p}{chrom}.annot.gz') for p in prefixes]
        n,a,b,ab = 0,0,0,0
        with open_text(paths[0]) as f, open_text(paths[1]) as g:
            # Current prep_nominal annotations are thin: one binary column in BIM order.
            if len(next(f).split())!=1 or len(next(g).split())!=1:
                raise ValueError('Deep check requires one-column thin QTL annotations')
            for x,y in itertools.zip_longest(f,g):
                if x is None or y is None:
                    raise ValueError(f'QTL annotation row counts differ: chr{chrom}')
                u,v = float(x.strip()),float(y.strip())
                if u not in (0,1) or v not in (0,1):
                    raise ValueError(f'Nonbinary QTL annotation: chr{chrom}')
                n+=1; a+=int(u); b+=int(v); ab+=int(u*v)
        if n!=references[chrom]['n_reference_snps']:
            raise ValueError(f'QTL/reference annotation row counts differ: chr{chrom}')
        for prefix,observed in zip(prefixes,[a,b]):
            if numbers(Path(f'{prefix}{chrom}.l2.M'))!=[observed]:
                raise ValueError(f'Annotation counts disagree with .l2.M: {prefix}{chrom}')
        for k,value in zip(totals,[n,a,b,ab]):
            totals[k]+=value
    union = totals['n_lncQTL']+totals['n_eQTL']-totals['n_overlap']
    totals['annotation_jaccard'] = totals['n_overlap']/union if union else ''
    return totals


def bh_adjust(values):
    """Benjamini-Hochberg; return adjusted P in original order."""
    order = sorted(range(len(values)),key=lambda i:values[i])
    result = [0.0]*len(values)
    previous = 1.0
    for rank in range(len(order),0,-1):
        index = order[rank-1]
        previous = min(previous,values[index]*len(order)/rank)
        result[index] = previous
    return result


def parse_results(path, categories):
    rows = read_tsv(path)
    out = []
    for label,category in categories.items():
        matches = [r for r in rows if r.get('Category')==category]
        if len(matches)!=1:
            raise ValueError(f'Expected exactly one {category} row in {path}; found {len(matches)}')
        row = matches[0]
        tau,se = float(row['Coefficient']),float(row['Coefficient_std_error'])
        if not math.isfinite(tau) or not math.isfinite(se) or se<=0:
            raise ValueError(f'Invalid coefficient/SE for {label}: {path}')
        z = tau/se
        out.append(dict(annotation=label,ldsc_category=category,conditional_tau=tau,SE=se,
                        CI95_lower=tau-1.959963984540054*se,CI95_upper=tau+1.959963984540054*se,
                        Z=z,P_two_sided=math.erfc(abs(z)/math.sqrt(2)),
                        Prop_SNPs=row.get('Prop._SNPs',''),Prop_h2=row.get('Prop._h2',''),
                        Enrichment=row.get('Enrichment',''),Enrichment_p=row.get('Enrichment_p','')))
    return out


def model_id(task):
    return f"{task['gwas']}_{task['dataset']}_{task['tissue']}_joint"


def result_status(task, output):
    path = output/'models'/model_id(task)/'status.json'
    if path.exists():
        try:
            return json.loads(path.read_text())
        except (ValueError,OSError):
            pass
    return dict(status='not_started')


def run_job(task, args, runtime):
    work = args.output/'models'/model_id(task)
    work.mkdir(parents=True,exist_ok=True)
    prefix = work/'joint'
    command = [args.ldsc_python,str(args.ldsc),'--h2',task['sumstats'],
        '--ref-ld-chr',','.join([task['lnc_prefix'],task['eqtl_prefix'],str(args.baseline)]),
        '--w-ld-chr',str(args.weights),'--frqfile-chr',str(args.frq),
        '--overlap-annot','--print-coefficients','--print-cov','--print-delete-vals',
        '--out',str(prefix)]
    signature = digest(dict(version=VERSION,command=command,runtime=runtime,
                            inputs=task['_fingerprints']))
    previous = result_status(task,args.output)
    categories = task['_categories']
    if not args.force and previous.get('status')=='ok' and previous.get('signature')==signature:
        try:
            parse_results(Path(str(prefix)+'.results'),categories)
            if 'Analysis finished' in Path(str(prefix)+'.log').read_text():
                return dict(task_id=model_id(task),status='skipped')
        except (OSError,ValueError,KeyError):
            pass
    state = dict(status='running',signature=signature,input_signature=task['_fingerprints'],command=command,
                 categories=categories,started_at=datetime.now(timezone.utc).isoformat())
    write_json(work/'status.json',state)
    atomic_text(work/'command.sh','#!/usr/bin/env bash\n'+shlex.join(command)+'\n')
    # Old outputs must never be mistaken for a successful retry.
    for suffix in ['.results','.log','.cov','.part_delete','.delete']:
        Path(str(prefix)+suffix).unlink(missing_ok=True)
    env = dict(os.environ,OPENBLAS_NUM_THREADS=str(args.threads),OMP_NUM_THREADS=str(args.threads),
               MKL_NUM_THREADS=str(args.threads),NUMEXPR_NUM_THREADS=str(args.threads))
    try:
        with (work/'console.log').open('w') as handle:
            process = subprocess.run(command,stdout=handle,stderr=subprocess.STDOUT,env=env,
                                     cwd=args.root/'runs_R')
        if process.returncode:
            raise ValueError(f'LDSC exited {process.returncode}; see {work}/console.log')
        parse_results(Path(str(prefix)+'.results'),categories)
        text = Path(str(prefix)+'.log').read_text()
        if 'Analysis finished' not in text or 'Traceback (most recent call last)' in text:
            raise ValueError(f'LDSC did not finish successfully: {prefix}.log')
        state.update(status='ok',message='')
    except (OSError,ValueError,KeyError) as exc:
        state.update(status='failed',message=str(exc))
    state['finished_at'] = datetime.now(timezone.utc).isoformat()
    write_json(work/'status.json',state)
    return dict(task_id=model_id(task),status=state['status'],message=state.get('message',''))


def summarize(tasks, output):
    rows, statuses = [],[]
    for task in tasks:
        work = output/'models'/model_id(task)
        state = result_status(task,output)
        info = {k:task[k] for k in ['gwas','dataset','tissue']}
        status,message = state.get('status','not_started'),state.get('message','')
        if status=='ok' and task.get('_fingerprints') and state.get('input_signature')!=task['_fingerprints']:
            status,message = 'stale_inputs','Previous fit used different inputs; rerun this model'
        effects = None
        if status=='ok':
            try:
                effects = parse_results(work/'joint.results',state['categories'])
            except (OSError,ValueError,KeyError) as exc:
                status,message = 'invalid_result',str(exc)
        text = (work/'joint.log').read_text() if (work/'joint.log').exists() else ''
        matches = re.findall(r'After merging with regression SNP LD, ([0-9]+) SNPs remain',text)
        chi = re.findall(r'Removed [0-9]+ SNPs with chi\^2 > [^\n]*\(([0-9]+) SNPs remain\)',text)
        n = chi[-1] if chi else (matches[-1] if matches else '')
        if status!='ok':
            n = ''
        statuses.append(dict(info,status=status,message=message,model_directory=str(work)))
        for effect in effects or [dict(annotation=label) for label,_ in KINDS]:
            rows.append(dict(info,**effect,status=status,message=message,n_regression_snps=n))
    valid = [i for i,r in enumerate(rows) if r['status']=='ok']
    qvals = bh_adjust([rows[i]['P_two_sided'] for i in valid])
    for row in rows:
        row.update(FDR_BH='',FDR_n_valid_tests=len(valid),FDR_n_planned_tests=len(rows),
                   FDR_scope='all_valid_annotations_in_this_manifest',
                   FDR_complete=len(valid)==len(rows))
    for i,q in zip(valid,qvals):
        rows[i]['FDR_BH'] = q
    fields = ['gwas','dataset','tissue','annotation','ldsc_category','status','message',
              'conditional_tau','SE','CI95_lower','CI95_upper','Z','P_two_sided','FDR_BH',
              'FDR_n_valid_tests','FDR_n_planned_tests','FDR_scope','FDR_complete',
              'n_regression_snps','Prop_SNPs','Prop_h2','Enrichment','Enrichment_p']
    write_tsv(output/'joint_results.tsv',rows,fields)
    write_tsv(output/'model_status.tsv',statuses)
    log(f'Summary: {len(valid)}/{len(rows)} valid annotation estimates; '+
        ('FDR complete' if len(valid)==len(rows) else 'FDR provisional for this manifest'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=DEFAULT_ROOT,help='runs_LDSC directory')
    parser.add_argument('--output',type=Path,default=DEFAULT_OUTPUT)
    parser.add_argument('--prep',type=Path,help='Default: ROOT/runs_R/prep_nominal')
    parser.add_argument('--baseline',type=Path,help='Chromosome prefix; default baseline v1.2')
    parser.add_argument('--weights',type=Path,help='Chromosome prefix')
    parser.add_argument('--frq',type=Path,help='Chromosome prefix')
    parser.add_argument('--bfile',type=Path,help='BIM prefix for --deep-check')
    parser.add_argument('--gwas-list',type=Path,help='Default ROOT/runs_R/input/CGS.txt, excluding CGS32')
    parser.add_argument('--gwas',nargs='+',help='Select GWAS IDs')
    parser.add_argument('--dataset',choices=['GTEx','TCGA'])
    parser.add_argument('--tissue',nargs='+',help='Exact tissue IDs; TCGA uses TCGA-BLCA etc.')
    parser.add_argument('--limit',type=int,help='First N GWAS/tissue models after selection')
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--threads',type=int,default=1)
    parser.add_argument('--ldsc',type=Path,help='Default ROOT/ldsc/ldsc.py')
    parser.add_argument('--ldsc-python',default='python',help='Python for LDSC, separate from this Python 3 driver')
    parser.add_argument('--plan-only',action='store_true',help='Validate inputs/write manifest; never invoke LDSC')
    parser.add_argument('--deep-check',action='store_true',help='Also stream SNP-order/binary annotation/overlap checks')
    parser.add_argument('--summary-only',action='store_true',help='Collect existing models using output/manifest.tsv only')
    parser.add_argument('--force',action='store_true',help='Rerun completed selected models')
    args = parser.parse_args()
    if min(args.jobs,args.threads)<1 or (args.limit is not None and args.limit<1):
        parser.error('--jobs, --threads and --limit must be positive')
    args.root,args.output = args.root.resolve(),args.output.resolve()
    if args.summary_only:
        summarize(read_tsv(args.output/'manifest.tsv'),args.output)
        return 0
    ref = args.root/'LDSC_material/S_LDSC_reference'
    for name,default in dict(prep=args.root/'runs_R/prep_nominal',
        baseline=ref/'baseline_v1.2/baseline.',
        weights=ref/'1000G_phase3_weights_hm3_no_MHC/weights.hm3_noMHC.',
        frq=ref/'1000G_phase3_frq/1000G.EUR.QC.',
        bfile=ref/'1000G_phase3_plinkfiles/1000G.EUR.QC.',
        ldsc=args.root/'ldsc/ldsc.py',gwas_list=args.root/'runs_R/input/CGS.txt').items():
        setattr(args,name,(getattr(args,name) or default).resolve())
    ids = [x for x in read_list(args.gwas_list) if x!='CGS32']
    if args.gwas:
        unknown = set(args.gwas)-set(ids)
        if unknown:
            parser.error(f'Unknown/excluded GWAS: {sorted(unknown)}')
        ids = [x for x in ids if x in args.gwas]
    tissues = [(ds,t) for ds in ['GTEx','TCGA'] if not args.dataset or ds==args.dataset
               for t in read_list(args.root/'runs_R/input'/f'{ds}_list.txt')]
    if args.tissue:
        unknown = set(args.tissue)-{t for _,t in tissues}
        if unknown:
            parser.error(f'Unknown tissues in selected dataset: {sorted(unknown)}')
        tissues = [(ds,t) for ds,t in tissues if t in args.tissue]
    tasks = [dict(gwas=g,dataset=ds,tissue=t) for g in ids for ds,t in tissues]
    if args.limit:
        tasks = tasks[:args.limit]
    if not tasks:
        parser.error('No selected models')
    args.output.mkdir(parents=True,exist_ok=True)
    previous_manifest = args.output/'manifest.tsv'
    if previous_manifest.exists():
        previous_ids = {model_id(t) for t in read_tsv(previous_manifest)}
        if previous_ids!={model_id(t) for t in tasks}:
            parser.error('Output already has a different model selection; use a separate --output directory')
    log(f'Checking inputs: {len(tasks)} models, {len(tasks)*2} annotation estimates; CGS32 excluded')
    _,base_fps = check_prefix(args.baseline)
    shared = list(base_fps)
    for chrom in range(1,23):
        for p in [Path(f'{args.weights}{chrom}.l2.ldscore.gz'),Path(f'{args.frq}{chrom}.frq')]:
            if not p.is_file() or not p.stat().st_size:
                raise ValueError(f'Missing/empty reference: {p}')
            shared.append(fingerprint(p))
    deep_ref = deep_reference_check(args) if args.deep_check else None
    cache,qc,stats_cache = {},[],{}
    for task in tasks:
        key = task['dataset'],task['tissue']
        if key not in cache:
            prefixes,categories,fps = [],{},[]
            for index,(label,kind) in enumerate(KINDS):
                prefix = args.prep/key[0]/kind/key[1]/'ldscores'/f'{key[1]}.{kind}.eqtl.'
                columns,files = check_prefix(prefix,binary=True)
                prefixes.append(str(prefix))
                categories[label] = columns[0]+f'_{index}'
                fps.extend(files)
            info = dict(dataset=key[0],tissue=key[1],check='files_headers_counts',
                        coordinate_build_validation='not_inferred_from_existing_LD_scores')
            if deep_ref is not None:
                info.update(deep_pair_check(prefixes,deep_ref),check='deep_SNP_order_binary_counts_overlap')
            qc.append(info)
            cache[key] = prefixes,categories,fps
            log(f'Validated {key[0]} {key[1]}')
        prefixes,categories,fps = cache[key]
        ss = args.root/'runs_R/output/sumstats_input_chr_formatted'/f"{task['gwas']}.formatted.sumstats.gz"
        if task['gwas'] not in stats_cache:
            if not ss.is_file() or not {'SNP','A1','A2','Z','N'}.issubset(header(ss)):
                raise ValueError(f'Missing/invalid GWAS sumstats header: {ss}')
            stats_cache[task['gwas']] = fingerprint(ss)
        task.update(sumstats=str(ss),lnc_prefix=prefixes[0],eqtl_prefix=prefixes[1],
                    _categories=categories,_fingerprints=digest([stats_cache[task['gwas']],*fps,*shared]))
    fields = ['gwas','dataset','tissue','sumstats','lnc_prefix','eqtl_prefix','_fingerprints']
    write_tsv(args.output/'manifest.tsv',tasks,fields)
    write_tsv(args.output/'input_qc.tsv',qc)
    write_json(args.output/'config.json',dict(version=VERSION,
        arguments={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
        reference_fingerprints=shared,
        note='Reuses existing annotations; structural checks cannot establish correct original QTL build mapping.'))
    if args.plan_only:
        log('Plan only: manifest/QC written; no Python dependency probe or LDSC execution')
        return 0
    executable = shutil.which(args.ldsc_python)
    if not executable:
        parser.error('LDSC Python not found; specify --ldsc-python /path/to/compatible/python')
    args.ldsc_python = str(Path(executable).absolute())
    if not args.ldsc.is_file():
        parser.error(f'LDSC script not found: {args.ldsc}')
    probe = subprocess.run([args.ldsc_python,'-c',
        'import sys,numpy,pandas,scipy,bitarray; print(sys.version); print(numpy.__version__,pandas.__version__,scipy.__version__)'],
        capture_output=True,text=True)
    if probe.returncode:
        parser.error('LDSC dependency probe failed:\n'+probe.stderr)
    runtime = dict(python=fingerprint(Path(args.ldsc_python)),dependencies=probe.stdout,
        ldsc=[fingerprint(p) for p in [args.ldsc,*sorted((args.ldsc.parent/'ldscore').glob('*.py'))]])
    write_json(args.output/'runtime.json',runtime)
    failed = 0
    try:
        with ThreadPoolExecutor(max_workers=args.jobs) as executor:
            futures = [executor.submit(run_job,t,args,runtime) for t in tasks]
            for n,future in enumerate(as_completed(futures),1):
                result = future.result()
                failed += result['status']=='failed'
                log(f"[{n}/{len(tasks)}] {result['task_id']}: {result['status']} {result.get('message','')}")
                if n%max(10,args.jobs)==0:
                    summarize(tasks,args.output)
    finally:
        summarize(tasks,args.output)
    return int(bool(failed))


if __name__=='__main__':
    try:
        sys.exit(main())
    except (OSError,ValueError,KeyError) as exc:
        log(f'ERROR: {exc}')
        sys.exit(1)
