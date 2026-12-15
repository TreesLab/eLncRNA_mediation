#!/usr/bin/env python3
"""Audit and run three shared QTL-annotation models for S-LDSC and fgwas.

Python 3 + numpy. Requires batch_joint_sldsc.py in the same scripts directory.
Default stage is audit; no model is launched until explicitly selected.
Default annotation: cisQTL_nominal.pass_threshold rows, without another P cutoff.
--nominal-p selects fixed-P mode; --nominal-all selects legacy unfiltered mode.
"""
import argparse
from array import array
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed, wait, FIRST_COMPLETED
import csv
import gzip
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time

import numpy as np
import batch_joint_sldsc as common

VERSION='nominal-all-shared-b38-position-annotations-v1'
MAPPING_VERSION='dbsnp-plus-chain-explicit-unknown-v2'
DEFAULT_OUTPUT='output/enrichment_qtl_pass_threshold'
QTL_READER_VERSION='nominal-P-column12-strict-v1'
KINDS=[('lncQTL','lncRNA'),('pc_eQTL','protein_coding')]
MODELS={'S1':[0],'S2':[1],'S3':[0,1]}


def selected_models(args):
    return {name:indices for name,indices in MODELS.items()
            if name in getattr(args,'models',MODELS)}


def save_npz(path,**data):
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile('wb',dir=path.parent,delete=False) as f:
        np.savez_compressed(f,**data);tmp=f.name
    os.replace(tmp,path)


def cached(path,signature):
    meta=path.with_suffix(path.suffix+'.json')
    return path.exists() and meta.exists() and json.loads(meta.read_text()).get('signature')==signature


def stamp(path,signature,**extra):
    common.write_json(path.with_suffix(path.suffix+'.json'),dict(signature=signature,**extra))


def annotation_prefix(args,ds,t,k):
    if k==2:return args.output/'prep/mapping_unknown/ldscores/mapping_unknown.'
    label,kind=KINDS[k]
    return args.output/'prep'/ds/kind/t/'ldscores'/f'{t}.{kind}.eqtl.'


def bed_source(args,ds,t,k):
    kind=KINDS[k][1]
    return args.nominal_beds/ds/kind/t/f'{t}.{kind}.eqtl.bed'


def nominal_source(args,ds,t,k):
    name=KINDS[k][1];folder=args.qtl_root/ds/'eQTLs'/t/name
    paths=[folder/f'{t}.{name}.cisQTL_nominal{suffix}' for suffix in
           ['.beta_fixed.txt','.txt','.beta_fixed.txt.gz','.txt.gz']]
    for path in paths:
        if path.is_file():return path
    raise ValueError(f'No full nominal QTL table found in {folder}; expected {paths[0].name} or {paths[1].name}; pass_threshold/BED cannot be used to apply a new P cutoff')


def pass_threshold_source(args,ds,t,k):
    name=KINDS[k][1];folder=args.qtl_root/ds/'eQTLs'/t/name
    paths=[folder/f'{t}.{name}.cisQTL_nominal.pass_threshold{suffix}' for suffix in ['.txt','.txt.gz']]
    for path in paths:
        if path.is_file():return path
    raise ValueError(f'No preselected pass_threshold QTL table: {paths[0]} (or .txt.gz); full nominal/P<1e-5/BED inputs will not be substituted')


def annotation_mode(args):
    if getattr(args,'pass_threshold',False):return 'nominal.pass_threshold'
    return 'nominal_p' if getattr(args,'nominal_p',None) is not None else 'nominal_all'


def read_nominal_positions(path,cutoff):
    """QTLtools nominal: chr=column9, 1-based POS=column10, P=column12.
    Keep a position if ANY tested cis-gene association passes P < cutoff.
    cutoff=None trusts preselected pass_threshold rows, without another P filter.
    Do not assume gene blocks or SNP rows are coordinate sorted."""
    data={str(c):set() for c in range(1,23)}
    qc=Counter({key:0 for key in ['n_input_rows','n_valid_p_rows','n_invalid_p_rows',
        'n_passing_autosomal_rows','n_passing_non_autosomal_rows']})
    with common.open_text(path) as f:
        for number,line in enumerate(f,1):
            if not line.strip() or line.startswith('#'):continue
            r=line.split()
            if len(r)<12:raise ValueError(f'Too few nominal QTL columns: {path}:{number}')
            qc['n_input_rows']+=1
            try:p=float(r[11])
            except ValueError:
                if number==1 and r[11].lower() in ['p','pval','pvalue','p_value','pval_nominal']:
                    qc['n_input_rows']-=1;continue
                qc['n_invalid_p_rows']+=1;continue
            if not math.isfinite(p) or not 0<=p<=1:
                qc['n_invalid_p_rows']+=1;continue
            qc['n_valid_p_rows']+=1
            if cutoff is None or p<cutoff:
                chrom=r[8].removeprefix('chr')
                if chrom not in data:qc['n_passing_non_autosomal_rows']+=1;continue
                pos=int(r[9])
                if pos<1:raise ValueError(f'Invalid QTL coordinate: {path}:{number}')
                data[chrom].add(pos);qc['n_passing_autosomal_rows']+=1
            if qc['n_input_rows']%1000000==0:
                common.log(f'{path.name}: {qc["n_input_rows"]:,} nominal rows; {qc["n_passing_autosomal_rows"]:,} passing associations')
    return {c:np.array(sorted(v),dtype=np.int64) for c,v in data.items()},dict(qc)


def read_membership_bed(path):
    """Single-base BED from the audited nominal_all script, sorted by chr/pos.
    Deduplicate streaming, without materializing repeated gene/SNP tests."""
    data={str(c):array('q') for c in range(1,23)}
    previous={};closed=set();current=None;rows=0
    with common.open_text(path) as f:
        for line in f:
            if not line.strip():continue
            r=line.split();chrom=r[0].removeprefix('chr')
            if chrom not in data:continue
            start,end=int(r[1]),int(r[2]);rows+=1
            if end!=start+1 or start<0:raise ValueError(f'Not a single-base BED interval: {path}: {line[:80]}')
            if chrom!=current:
                if chrom in closed:raise ValueError(f'BED chromosomes not contiguous: {path}')
                if current is not None:closed.add(current)
                current=chrom
            old=previous.get(chrom,-1)
            if end<old:raise ValueError(f'BED positions not sorted: {path}')
            if end!=old:data[chrom].append(end)
            previous[chrom]=end
    return {c:np.asarray(v,dtype=np.int64) for c,v in data.items()},rows


def membership(args,ds,t):
    path=args.output/'canonical'/f'{ds}_{t}.npz'
    cutoff=getattr(args,'nominal_p',None)
    mode=annotation_mode(args)
    source_fn=pass_threshold_source if mode=='nominal.pass_threshold' else (nominal_source if mode=='nominal_p' else bed_source)
    sources=[source_fn(args,ds,t,k) for k in [0,1]]
    signature=common.digest([VERSION,QTL_READER_VERSION,mode,cutoff,[common.fingerprint(p) for p in sources]])
    definition={'nominal.pass_threshold':'Union of preselected cisQTL_nominal.pass_threshold positions, no additional fixed P filter',
                'nominal_all':'Union of ALL nominal tested SNP positions, no P filter',
                'nominal_p':f'Union of tested SNP positions with at least one cis association P < {cutoff}' }[mode]
    if not cached(path,signature):
        data={};qc=[]
        for k,source in enumerate(sources):
            label=mode if mode!='nominal_p' else f'nominal P < {cutoff:g}'
            common.log(f'Canonical {label}: {ds}/{t}/{KINDS[k][0]}: {source}')
            if mode=='nominal_all':
                positions,n=read_membership_bed(source);counts=dict(n_input_rows=n)
            else:positions,counts=read_nominal_positions(source,None if mode=='nominal.pass_threshold' else cutoff)
            data.update({f'{k}_{c}':v for c,v in positions.items()})
            qc.append(dict(annotation=KINDS[k][0],**counts,n_unique_positions=sum(map(len,positions.values()))))
        save_npz(path,**data);stamp(path,signature,source_files=[common.fingerprint(p) for p in sources],qc=qc,
            nominal_p_cutoff=cutoff,annotation_source=mode,
            definition=definition+'; b38 position-based, not allele-specific')
    with np.load(path,allow_pickle=False) as f:
        return {k:f[k].copy() for k in f.files},signature


def contains(sorted_positions,positions):
    if not len(sorted_positions):return np.zeros(len(positions),dtype=np.int8)
    ix=np.searchsorted(sorted_positions,positions)
    return ((ix<len(sorted_positions))&(sorted_positions[np.minimum(ix,len(sorted_positions)-1)]==positions)).astype(np.int8)


def chain_positions(path,chrom,requests):
    """Map 1-based single bases through UCSC hg19ToHg38 chains.
    Only a single distinct destination on the same primary chromosome is usable.
    No score-based selection between competing destinations, no gap interpolation.
    Position annotations do not require alleles to be reoriented."""
    ordered=sorted((p-1,s) for s,p in requests.items())
    positions=np.array([p for p,s in ordered],dtype=np.int64)
    hits=defaultdict(set);active=False;seen_header=False
    with common.open_text(path) as f:
        for line in f:
            r=line.split()
            if not r:continue
            if r[0]=='chain':
                if len(r)!=13:raise ValueError(f'Malformed chain header: {path}')
                if r[2]=='chr1' and int(r[3])!=249250621:
                    raise ValueError('Expected hg19 source coordinates in hg19ToHg38 chain')
                active=r[2]=='chr'+str(chrom)
                if not active:continue
                if r[4]!='+':raise ValueError('Unsupported negative source strand in chain')
                seen_header=True;old=int(r[5]);new=int(r[10]);dest=r[7];size=int(r[8]);strand=r[9]
                continue
            if not active:continue
            length=int(r[0]);lo=int(np.searchsorted(positions,old));hi=int(np.searchsorted(positions,old+length))
            for i in range(lo,hi):
                offset=int(positions[i])-old
                pos0=new+offset if strand=='+' else size-(new+offset)-1
                hits[ordered[i][1]].add((dest,pos0+1))
            if len(r)==3:old+=length+int(r[1]);new+=length+int(r[2])
            elif len(r)==1:active=False
            else:raise ValueError(f'Malformed chain block: {path}')
    if not seen_header:raise ValueError(f'No source chr{chrom} in chain: {path}')
    mapped={};reasons={}
    for snp in requests:
        candidates=hits.get(snp,set())
        if len(candidates)==1:
            c,p=next(iter(candidates))
            if c=='chr'+str(chrom) and p>0:mapped[snp]=p
            else:reasons[snp]='chain_nonprimary_or_cross_chromosome'
        elif candidates:reasons[snp]='chain_multiple_destinations'
        else:reasons[snp]='chain_unmapped_or_alignment_gap'
    return mapped,reasons


def has_unknown_reference(args):
    if getattr(args,'unmapped_reference','error')!='separate':return False
    if not hasattr(args,'_has_unknown_reference'):
        total=0
        for c in range(1,23):
            p=args.output/'reference_map'/f'chr{c}.npz.json'
            if not p.exists():raise ValueError('Finish step 1 reference mapping before running models')
            total+=int(json.loads(p.read_text()).get('n_unknown',0))
        args._has_unknown_reference=total>0
    return args._has_unknown_reference


def reference_source(args,chrom):
    if args.reference_map:
        return Path(str(args.reference_map).replace('{chr}',str(chrom)))
    source=args.dbsnp/f'homo_sapiens-chr{chrom}.vcf.gz'
    return source if source.exists() else args.dbsnp/f'chr{chrom}.txt'


def reference_map(args,chrom):
    """Map reference rsIDs to b38 positions, preserving exact BIM row order.
    Missing/ambiguous mappings are fatal, never silently annotated as negatives."""
    bim=Path(f'{args.bfile}{chrom}.bim')
    source=reference_source(args,chrom)
    out=args.output/'reference_map'/f'chr{chrom}.npz'
    chain=getattr(args,'chain',None)
    mode=getattr(args,'unmapped_reference','error')
    signature=common.digest([VERSION,MAPPING_VERSION,mode,common.fingerprint(bim),common.fingerprint(source),
                             common.fingerprint(chain) if chain and chain.is_file() else None])
    prior=getattr(args,'reference_cache',None)
    if not cached(out,signature) and prior:
        old=prior/f'chr{chrom}.npz'
        if cached(old,signature):
            out.parent.mkdir(parents=True,exist_ok=True)
            for suffix in ['.npz','.npz.json','.initial_missing.tsv','.missing.tsv','.mapping_qc.json']:
                src=prior/f'chr{chrom}{suffix}';dst=out.parent/src.name
                if src.is_file() and src.resolve()!=dst.resolve():shutil.copy2(src,dst)
            common.log(f'Reused validated reference chr{chrom} mapping cache: {old}')
    if not cached(out,signature):
        ids=[];original=[]
        with bim.open() as f:
            for line in f:
                r=line.split();ids.append(r[1]);original.append(int(r[3]))
        if len(ids)!=len(set(ids)):raise ValueError(f'Duplicate reference SNP IDs: {bim}')
        wanted=set(ids);positions={};ambiguous=set()
        common.log(f'Mapping reference chr{chrom} rsIDs to b38: {source}')
        with common.open_text(source) as f:
            if args.reference_map:
                for r in csv.DictReader(f,delimiter='\t'):
                    snp=r['SNP']
                    if snp not in wanted:continue
                    if str(r['CHR']).removeprefix('chr')!=str(chrom):continue
                    p=int(r['BP38'])
                    if snp in positions and positions[snp]!=p:ambiguous.add(snp)
                    positions[snp]=p
            else:
                for line in f:
                    if line.startswith('#'):continue
                    r=line.split()
                    if source.name.endswith(('.vcf','.vcf.gz')):
                        if len(r)<5 or r[0].removeprefix('chr')!=str(chrom):continue
                        candidates=[s for s in r[2].split(';') if s in wanted];p=int(r[1])
                    else:
                        if len(r)<4 or r[0] not in wanted:continue
                        fields=r[3].split('_')
                        if len(fields)<2 or fields[0].removeprefix('chr')!=str(chrom):continue
                        candidates=[r[0]];p=int(fields[1])
                    for snp in candidates:
                        if snp in positions and positions[snp]!=p:ambiguous.add(snp)
                        positions[snp]=p
        missing=[s for s in ids if s not in positions or s in ambiguous or positions[s]<=0]
        initial=list(missing);missing_set=set(missing)
        method={s:'dbsnp' for s in ids if s not in missing_set}
        reasons={s:'ambiguous_dbSNP' if s in ambiguous else 'no_dbSNP_mapping' for s in missing}
        original_by_id=dict(zip(ids,original))
        if missing and chain and chain.is_file():
            requests={s:original_by_id[s] for s in missing if s not in ambiguous}
            rescued,failures=chain_positions(chain,chrom,requests)
            positions.update(rescued);method.update({s:'hg19ToHg38_chain' for s in rescued});reasons.update(failures)
            missing=[s for s in missing if s not in rescued]
        common.write_tsv(out.with_suffix('.initial_missing.tsv'),[dict(SNP=s) for s in initial],['SNP'])
        common.write_tsv(out.with_suffix('.missing.tsv'),[dict(SNP=s,BP_original=original_by_id[s],reason=reasons[s]) for s in missing],['SNP','BP_original','reason'])
        qc=dict(n_reference=len(ids),n_initial_missing=len(initial),n_chain_rescued=sum(v=='hg19ToHg38_chain' for v in method.values()),
                n_unknown=len(missing),unknown_reasons=dict(Counter(reasons[s] for s in missing)),mode=mode)
        common.write_json(out.with_suffix('.mapping_qc.json'),qc)
        common.log(f'Reference chr{chrom}: {qc["n_initial_missing"]} initially missing; {qc["n_chain_rescued"]} chain-rescued; {len(missing)} unresolved')
        if missing and mode=='error':raise ValueError(f'{len(missing)} reference SNPs still lack unique b38 positions on chr{chrom}; see {out.with_suffix(".missing.tsv")}. Supply mappings, or explicitly use --unmapped-reference separate to fit a mapping-unknown nuisance annotation in ALL S-LDSC models.')
        unknown=set(missing)
        save_npz(out,SNP=np.array(ids),BP38=np.array([0 if s in unknown else positions[s] for s in ids],dtype=np.int64),
                 BP_original=np.array(original,dtype=np.int64),KNOWN=np.array([s not in unknown for s in ids],dtype=np.int8),
                 METHOD=np.array([method.get(s,'unknown') for s in ids]))
        stamp(out,signature,n_snps=len(ids),n_unknown=len(missing),source=common.fingerprint(source),
              additional_sources=[common.fingerprint(chain)] if chain and chain.is_file() else [],qc=qc)
    with np.load(out,allow_pickle=False) as f:return {k:f[k].copy() for k in f.files},signature


def write_unknown_annotation(args,chrom,mapping,signature):
    path=Path(f'{annotation_prefix(args,"_shared","mapping_unknown",2)}{chrom}.annot.gz')
    if not cached(path,signature):
        path.parent.mkdir(parents=True,exist_ok=True)
        with gzip.open(path,'wt') as f:
            f.write('mapping_unknown\n')
            for v in mapping['KNOWN']:f.write(str(1-int(v))+'\n')
        stamp(path,signature,n_unknown=int(np.sum(mapping['KNOWN']==0)))


def project_annotations(args,tissues,write_unknown=True):
    # Mapping is reused across all tissues. No full b38 coordinates are compared
    # directly to hg19 BIM coordinates.
    for ds,t in tissues:
        data,msig=membership(args,ds,t);qc=[]
        for chrom in range(1,23):
            mapping,rsig=reference_map(args,chrom);bits=[]
            if write_unknown and getattr(args,'unmapped_reference','error')=='separate':
                write_unknown_annotation(args,chrom,mapping,rsig)
            for k in [0,1]:
                values=contains(data[f'{k}_{chrom}'],mapping['BP38'])*mapping['KNOWN'];bits.append(values)
                path=Path(f'{annotation_prefix(args,ds,t,k)}{chrom}.annot.gz')
                sig=common.digest([msig,rsig,k])
                if not cached(path,sig):
                    path.parent.mkdir(parents=True,exist_ok=True)
                    with gzip.open(path,'wt') as f:
                        f.write(KINDS[k][0]+'\n')
                        for v in values:f.write(str(int(v))+'\n')
                    stamp(path,sig,n_snps=len(values),n_annotated=int(values.sum()))
            qc.append(dict(dataset=ds,tissue=t,chromosome=chrom,n_reference=len(bits[0]),
                n_lncQTL=int(bits[0].sum()),n_pc_eQTL=int(bits[1].sum()),n_overlap=int((bits[0]*bits[1]).sum()),
                n_discordant=int(np.sum(bits[0]!=bits[1])),n_mapping_unknown=int(np.sum(mapping['KNOWN']==0))))
        common.write_tsv(args.output/'annotation_qc'/f'{ds}_{t}.tsv',qc)


def parse_fgwas(prefix,labels):
    with Path(str(prefix)+'.params').open() as f:rows=list(csv.DictReader(f,delimiter=' ',skipinitialspace=True))
    result=[]
    for label in labels:
        matches=[r for r in rows if r['parameter']==label+'_ln']
        if len(matches)!=1:raise ValueError(f'Expected one {label}_ln coefficient: {prefix}')
        r=matches[0];estimate=float(r['estimate'])
        if not math.isfinite(estimate):raise ValueError(f'Nonfinite fgwas estimate: {prefix}')
        lo,hi=r['CI_lo'],r['CI_hi']
        exact=not any(x=='fail' or x.startswith(('<','>')) for x in [lo,hi])
        status='exact' if exact else ('failed' if 'fail' in [lo,hi] else 'censored')
        low=float(lo) if exact else '';high=float(hi) if exact else ''
        if exact and (not math.isfinite(low) or not math.isfinite(high) or not low<=estimate<=high):
            raise ValueError(f'Invalid fgwas native likelihood CI: {prefix}')
        def exp_or_blank(x):
            try:return math.exp(x)
            except (OverflowError,TypeError):return ''
        result.append(dict(annotation=label,ln_enrichment=estimate,CI95_lower=low,CI95_upper=high,
            CI_lower_raw=lo,CI_upper_raw=hi,CI_status=status,enrichment=exp_or_blank(estimate),
            enrichment_CI_lower=exp_or_blank(low),enrichment_CI_upper=exp_or_blank(high),
            CI_method='fgwas_native_logL_drop_2_other_parameters_fixed',CI_level='approx_95_percent'))
    llk=Path(str(prefix)+'.llk').read_text()
    match=re.search(r'^ln\(lk\):\s*(\S+)',llk,re.M)
    if not match or not math.isfinite(float(match[1])):raise ValueError(f'Invalid fgwas likelihood: {prefix}')
    for r in result:r['log_likelihood']=float(match[1])
    return result


def run_command(command,work,signature,validate,args):
    work.mkdir(parents=True,exist_ok=True);statepath=work/'status.json'
    if statepath.exists() and not args.force:
        old=json.loads(statepath.read_text())
        if old.get('signature')==signature and old.get('status')=='ok':
            try:validate();return 'skipped'
            except (OSError,ValueError,KeyError):pass
    common.write_json(statepath,dict(status='running',signature=signature,command=command))
    common.atomic_text(work/'command.sh','#!/usr/bin/env bash\n'+shlex.join(command)+'\n')
    # Protect against stale outputs after an unsuccessful retry.
    for suffix in ['.results','.params','.llk','.log','.l2.ldscore.gz','.l2.M','.l2.M_5_50']:
        (work/('result'+suffix)).unlink(missing_ok=True)
    try:
        env=dict(os.environ,OPENBLAS_NUM_THREADS=str(args.threads),OMP_NUM_THREADS=str(args.threads),MKL_NUM_THREADS=str(args.threads))
        with (work/'console.log').open('w') as f:
            process=subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,env=env)
        if process.returncode:raise ValueError(f'Exit {process.returncode}; see {work}/console.log')
        validate();status='ok';message=''
    except (ValueError,OSError,KeyError) as exc:status='failed';message=str(exc)
    common.write_json(statepath,dict(status=status,signature=signature,command=command,message=message))
    return status


def ldscore_job(args,ds,t,k,chrom):
    prefix=annotation_prefix(args,ds,t,k);annot=Path(f'{prefix}{chrom}.annot.gz')
    work=args.output/'ldscore_jobs'/f'{ds}_{t}_{k}_{chrom}';dest=work/'result'
    command=[args.ldsc_python,str(args.ldsc),'--l2','--bfile',f'{args.bfile}{chrom}',
        '--ld-wind-cm','1','--annot',str(annot),'--thin-annot','--print-snps',f'{args.print_snps}{chrom}','--out',str(dest)]
    sources=[annot,Path(f'{args.print_snps}{chrom}'),args.ldsc,
             *[Path(f'{args.bfile}{chrom}{s}') for s in ['.bed','.bim','.fam']]]
    sources.extend(sorted((args.ldsc.parent/'ldscore').glob('*.py')))
    sources.append(Path(args.ldsc_python))
    sig=common.digest([VERSION,command,[common.fingerprint(p) for p in sources]])
    def validate():
        for ext in ['.l2.ldscore.gz','.l2.M','.l2.M_5_50']:
            p=Path(str(dest)+ext)
            if not p.is_file() or not p.stat().st_size:raise ValueError(f'Missing {p}')
    status=run_command(command,work,sig,validate,args)
    if status in ['ok','skipped']:
        for ext in ['.l2.ldscore.gz','.l2.M','.l2.M_5_50']:
            target=Path(f'{prefix}{chrom}{ext}');source=Path(str(dest)+ext)
            if not target.exists() or target.stat().st_mtime_ns!=source.stat().st_mtime_ns:shutil.copy2(source,target)
    return status


def sorted_gwas(args,g):
    source=args.gwas_ma/f'{g}.ma';dest=args.output/'gwas_cache'/f'{g}.gz'
    sig=common.digest([VERSION,common.fingerprint(source)])
    if cached(dest,sig):return dest,sig
    dest.parent.mkdir(parents=True,exist_ok=True)
    db=dest.with_suffix('.sqlite');db.unlink(missing_ok=True)
    con=sqlite3.connect(db);con.execute('CREATE TABLE gwas (c INTEGER,p INTEGER,s TEXT,f REAL,z REAL,n REAL,PRIMARY KEY(c,p))')
    counts=Counter();batch=[]
    with common.open_text(source) as f:
        for r in csv.DictReader(f,delimiter='\t'):
            counts['input_rows']+=1
            match=re.fullmatch(r'(?:chr)?(\d+)_(\d+)_[^_]+_[^_]+(?:_b38)?',r['SNP'])
            if not match or not 1<=int(match[1])<=22 or int(match[2])<1:counts['non_autosomal_or_invalid_ID']+=1;continue
            try:
                beta,se,freq,n=map(float,[r['b'],r['se'],r['freq'],r['n']]);z=beta/se
                if se<=0 or n<=0 or not 0<freq<1 or not all(map(math.isfinite,[beta,se,freq,n,z])):raise ValueError()
            except (ValueError,ZeroDivisionError):counts['invalid_statistics']+=1;continue
            batch.append((int(match[1]),int(match[2]),r['SNP'],freq,z,n))
            if len(batch)>=10000:con.executemany('INSERT OR IGNORE INTO gwas VALUES (?,?,?,?,?,?)',batch);con.commit();batch=[]
    if batch:con.executemany('INSERT OR IGNORE INTO gwas VALUES (?,?,?,?,?,?)',batch);con.commit()
    counts['unique_positions']=con.execute('SELECT count(*) FROM gwas').fetchone()[0]
    counts['duplicate_position_rows']=counts['input_rows']-counts['non_autosomal_or_invalid_ID']-counts['invalid_statistics']-counts['unique_positions']
    if not counts['unique_positions']:raise ValueError(f'No valid GWAS variants: {source}')
    with gzip.open(dest,'wt',compresslevel=1) as f:
        f.write('SNPID\tCHR\tPOS\tF\tZ\tN\n')
        for c,pos,s,fr,z,n in con.execute('SELECT * FROM gwas ORDER BY c,p'):
            f.write(f'{s}\t{c}\t{pos}\t{fr}\t{z}\t{n}\n')
    con.close();db.unlink();stamp(dest,sig,**counts,source=common.fingerprint(source))
    return dest,sig


def fgwas_context(args,ds,t,g):
    started=time.perf_counter()
    data,msig=membership(args,ds,t);base,gsig=sorted_gwas(args,g)
    work=args.output/'fgwas'/f'{g}_{ds}_{t}';work.mkdir(parents=True,exist_ok=True)
    inputfile=work/'input.gz';input_sig=common.digest([msig,gsig])
    context_sig=common.digest([VERSION,input_sig,common.fingerprint(Path(args.fgwas)),args.fgwas_k,list(selected_models(args))])
    context_state=work/'context.json'
    if context_state.exists() and not args.force and json.loads(context_state.read_text()).get('signature')==context_sig:
        try:
            for model,indices in selected_models(args).items():
                state=json.loads((work/model/'status.json').read_text())
                if state['status']=='ok':parse_fgwas(work/model/'result',[KINDS[k][0] for k in indices])
                elif state['status']!='not_identifiable':raise ValueError('Incomplete previous model')
            return 'skipped'
        except (OSError,ValueError,KeyError):pass
    # Prepare a shared input for the selected fits, retaining the same sorted rows.
    if not cached(inputfile,input_sig):
        counts=Counter()
        with tempfile.NamedTemporaryFile(dir=work,delete=False) as tmp:temporary=Path(tmp.name)
        try:
            with gzip.open(base,'rt') as f,gzip.open(temporary,'wt',compresslevel=1) as out:
                out.write('SNPID\tCHR\tPOS\tF\tZ\tN\tlncQTL\tpc_eQTL\n');next(f)
                chunk=[]
                def flush(rows):
                    if not rows:return
                    for chrom in {r[1] for r in rows}:
                        subset=[r for r in rows if r[1]==chrom];positions=np.array([int(r[2]) for r in subset],dtype=np.int64)
                        a=contains(data['0_'+chrom],positions);b=contains(data['1_'+chrom],positions)
                        out.writelines('\t'.join(r)+f'\t{int(x)}\t{int(y)}\n' for r,x,y in zip(subset,a,b))
                        counts['n_snps']+=len(subset);counts['n_lncQTL']+=int(a.sum());counts['n_pc_eQTL']+=int(b.sum());counts['n_overlap']+=int((a*b).sum());counts['n_discordant']+=int(np.sum(a!=b))
                # Flush at chromosome boundaries to preserve numeric order.
                for line in f:
                    r=line.rstrip().split('\t')
                    if chunk and (r[1]!=chunk[-1][1] or len(chunk)>=50000):flush(chunk);chunk=[]
                    chunk.append(r)
                flush(chunk)
            os.replace(temporary,inputfile);stamp(inputfile,input_sig,**counts)
        finally:temporary.unlink(missing_ok=True)
    meta=json.loads(inputfile.with_suffix(inputfile.suffix+'.json').read_text())
    statuses=[];timings=dict(worker_pid=os.getpid(),prepare_seconds=time.perf_counter()-started,models=[])
    for model,indices in selected_models(args).items():
        dest=work/model/'result';labels=[KINDS[k][0] for k in indices]
        if model=='S3' and meta['n_discordant']==0:
            common.write_json(dest.parent/'status.json',dict(status='not_identifiable',message='Annotations identical on GWAS SNPs'));statuses.append('not_identifiable');continue
        command=[args.fgwas,'-i',str(inputfile),'-w','+'.join(labels),'-k',str(args.fgwas_k),'-o',str(dest)]
        sig=common.digest([VERSION,input_sig,command,common.fingerprint(Path(args.fgwas))])
        model_started=time.perf_counter()
        statuses.append(run_command(command,dest.parent,sig,lambda d=dest,l=labels:parse_fgwas(d,l),args))
        timings['models'].append(dict(model=model,status=statuses[-1],elapsed_seconds=time.perf_counter()-model_started))
    if not args.keep_fgwas_inputs and all(s in ['ok','skipped','not_identifiable'] for s in statuses):inputfile.unlink(missing_ok=True)
    if all(s in ['ok','skipped','not_identifiable'] for s in statuses):common.write_json(context_state,dict(signature=context_sig))
    timings['context_seconds']=time.perf_counter()-started;common.write_json(work/'timings.json',timings)
    return 'failed' if 'failed' in statuses else 'ok'


def context_pool(stage,jobs):
    # Python input-building loops can run on separate cores; native fgwas also
    # runs independently. LDSC keeps its existing subprocess/thread scheduling.
    factory=ProcessPoolExecutor if stage=='fgwas' else ThreadPoolExecutor
    return factory(max_workers=jobs)


def run_contexts(args,stage,fn,tasks):
    """Keep only jobs contexts in flight, allowing interruption without queuing all contexts."""
    failed=0;remaining=iter(tasks)
    with context_pool(stage,args.jobs) as pool:
        pending={}
        def fill():
            while len(pending)<args.jobs:
                r=next(remaining,None)
                if r is None:return
                pending[pool.submit(fn,args,r['dataset'],r['tissue'],r['GWAS'])]=r
        fill()
        while pending:
            completed,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in completed:
                r=pending.pop(future)
                try:status=future.result()
                except (OSError,ValueError,KeyError) as exc:
                    status='failed';common.log(f'{stage} {r}: {exc}')
                common.log(f'{stage} {r}: {status}');failed+=status=='failed'
            fill()
    return failed


def sldsc_context(args,ds,t,g):
    ss=args.ldsc_root/'runs_R/output/sumstats_input_chr_formatted'/f'{g}.formatted.sumstats.gz'
    columns=[];files=[ss,args.ldsc]
    for k in [0,1]:
        names,fps=common.check_prefix(annotation_prefix(args,ds,t,k),binary=True);columns.append(names[0]);files.extend(Path(f['path']) for f in fps)
    unknown=has_unknown_reference(args)
    if unknown:
        _,fps=common.check_prefix(annotation_prefix(args,ds,t,2),binary=True)
        files.extend(Path(f['path']) for f in fps)
    files.extend(sorted((args.ldsc.parent/'ldscore').glob('*.py')))
    shared=[common.fingerprint(p) for p in files]
    for base in [args.baseline,args.weights,args.frq]:
        shared.extend(common.fingerprint(p) for p in sorted(Path(base).parent.glob(Path(base).name+'*')) if p.is_file())
    statuses=[]
    for model,indices in selected_models(args).items():
        work=args.output/'sldsc'/f'{g}_{ds}_{t}'/model;dest=work/'result'
        qc=args.output/'annotation_qc'/f'{ds}_{t}.tsv'
        if model=='S3' and qc.exists() and sum(int(r['n_discordant']) for r in common.read_tsv(qc))==0:
            common.write_json(work/'status.json',dict(status='not_identifiable',message='Annotations identical on reference SNPs'))
            statuses.append('not_identifiable');continue
        prefixes=[str(args.baseline)]+([str(annotation_prefix(args,ds,t,2))] if unknown else [])+[str(annotation_prefix(args,ds,t,k)) for k in indices]
        # Baseline first: target suffixes must follow actual concatenation order.
        categories={KINDS[k][0]:columns[k]+f'_{j+1+int(unknown)}' for j,k in enumerate(indices)}
        command=[args.ldsc_python,str(args.ldsc),'--h2',str(ss),'--ref-ld-chr',','.join(prefixes),
            '--w-ld-chr',str(args.weights),'--frqfile-chr',str(args.frq),'--overlap-annot',
            '--print-coefficients','--print-cov','--print-delete-vals','--out',str(dest)]
        sig=common.digest([VERSION,command,shared,common.fingerprint(Path(args.ldsc_python))])
        def validate(d=dest,c=categories):
            common.parse_results(Path(str(d)+'.results'),c)
            text=Path(str(d)+'.log').read_text()
            if 'Analysis finished' not in text or 'Traceback (most recent call last)' in text:raise ValueError('LDSC log contains an error or is incomplete')
        status=run_command(command,work,sig,validate,args)
        if status in ['ok','skipped']:
            common.write_json(work/'categories.json',categories)
            common.write_json(work/'covariates.json',dict(mapping_unknown=unknown,
                baseline_adjustment='baseline_v1.2_plus_mapping_unknown' if unknown else 'baseline_v1.2'))
        statuses.append(status)
    return 'failed' if 'failed' in statuses else 'ok'


def collect(args,tasks):
    rows=[];states=[]
    configpath=args.output/'config.json'
    config=json.loads(configpath.read_text()) if configpath.exists() else {}
    cutoff=config.get('nominal_p') if config else getattr(args,'nominal_p',None)
    mode=('nominal.pass_threshold' if config.get('pass_threshold',False) else
          ('nominal_p' if cutoff is not None else 'nominal_all')) if config else annotation_mode(args)
    for task in tasks:
        g,ds,t=task['GWAS'],task['dataset'],task['tissue']
        for tool in ['sldsc','fgwas']:
            for model,indices in selected_models(args).items():
                work=args.output/tool/f'{g}_{ds}_{t}'/model;state=work/'status.json'
                status=json.loads(state.read_text()) if state.exists() else dict(status='not_started')
                info=dict(task,tool=tool,model=model,status=status['status'],message=status.get('message',''),
                          QTL_annotation_source=mode,
                          QTL_nominal_P_cutoff=('source_pass_threshold_not_fixed' if mode=='nominal.pass_threshold' else ('none_all_tested' if cutoff is None else cutoff)))
                if (work/'covariates.json').exists():info.update(json.loads((work/'covariates.json').read_text()))
                states.append(info)
                effects=[]
                if status['status']=='ok':
                    try:
                        if tool=='sldsc':
                            cat=json.loads((work/'categories.json').read_text());effects=common.parse_results(work/'result.results',cat)
                        else:effects=parse_fgwas(work/'result',[KINDS[k][0] for k in indices])
                    except (ValueError,OSError,KeyError) as exc:info.update(status='invalid_result',message=str(exc))
                for effect in effects or [dict(annotation=KINDS[k][0]) for k in indices]:
                    rows.append(dict(info,**effect,effect_type='mutually_adjusted' if model=='S3' else 'single_annotation'))
    for model in selected_models(args):
        valid=[r for r in rows if r['tool']=='sldsc' and r['model']==model and r['status']=='ok']
        for r,q in zip(valid,common.bh_adjust([r['P_two_sided'] for r in valid])):
            r['FDR_BH']=q;r['FDR_scope']=f'SLDSC_{model}_all_successful_target_coefficients';r['FDR_n_tests']=len(valid)
    for tool in ['sldsc','fgwas']:
        common.write_tsv(args.output/f'{tool}_results.tsv',[r for r in rows if r['tool']==tool])
    common.write_tsv(args.output/'model_status.tsv',states)
    return states


def table_s2_audit(args):
    """Compare old published numbers with their actual raw result folders.
    This never feeds old coefficients into the new fits."""
    dest=args.output/'tableS2_audit.tsv'
    if args.skip_table_s2_audit or (args.stage!='audit' and dest.exists()):return
    import openpyxl
    if not args.table_s2.is_file():raise ValueError(f'Missing Table S2: {args.table_s2}; use --table-s2 or --skip-table-s2-audit')
    common.log(f'Auditing published Table S2: {args.table_s2}')
    book=openpyxl.load_workbook(args.table_s2,read_only=True,data_only=True)
    rows=[];params_cache={};traits=defaultdict(set);counts=Counter()
    def equal(a,b):
        try:return math.isclose(float(a),float(b),rel_tol=1e-7,abs_tol=1e-20)
        except (ValueError,TypeError):return False
    def old_number(s):
        try:return float(s.lstrip('<>'))
        except (ValueError,TypeError,AttributeError):return None
    try:
        for sheet in book:
            it=sheet.iter_rows(values_only=True);headers=next(it)
            for values in it:
                r=dict(zip(headers,values));counts[sheet.title]+=1
                if sheet.title=='fgwas':
                    g=r['GWAS-ID'];ds=r['tissue_dataset'];t=str(r['tissue'])
                    if not g or not ds:continue
                    if ds=='TCGA' and not t.startswith('TCGA-'):t='TCGA-'+t
                    traits['fgwas'].add(g)
                    for label,tag,prefix in [('lncQTL','lnc','lncQTL'),('pc_eQTL','pc','eQTL')]:
                        for folder in ['output_fgwas','output_fgwas_ma']:
                            path=args.root/'runs_fgwas'/folder/f'fgwas_{ds}_{tag}_{g}.gwas_summary.txt.params'
                            key=str(path)
                            if key not in params_cache:
                                if path.exists():
                                    with path.open() as f:params_cache[key]={p['parameter']:p for p in csv.DictReader(f,delimiter=' ',skipinitialspace=True)}
                                else:params_cache[key]={}
                            raw=params_cache[key].get(t+'_ln')
                            item=dict(tool='fgwas',GWAS=g,dataset=ds,tissue=t,annotation=label,source=str(path),
                                estimate_excel=r[prefix+'_estimate'],status='missing_raw_parameter')
                            if raw:
                                est=old_number(raw['estimate']);lo=old_number(raw['CI_lo']);hi=old_number(raw['CI_hi'])
                                match=equal(r[prefix+'_estimate'],est) and equal(r[prefix+'_LowerCI'],lo) and equal(r[prefix+'_UpperCI'],hi)
                                item.update(estimate_raw=est,CI_lower_raw=raw['CI_lo'],CI_upper_raw=raw['CI_hi'],
                                    status='match' if match else 'mismatch',
                                    censored_raw=any(str(raw[k]).startswith(('<','>')) for k in ['CI_lo','CI_hi']))
                            rows.append(item)
                elif sheet.title=='s-LDSC':
                    g,ds,t=r['gwas'],r['dataset'],r['tissue'];label=r['type']
                    if not g or not ds:continue
                    traits['sldsc'].add(g)
                    k='lncRNA' if label=='lncQTL' else 'protein_coding'
                    path=args.ldsc_root/'runs_R/results_baseline_v1.2_nominal_all'/f'{g}_{ds}_{t}_{k}_partitioned.results'
                    item=dict(tool='sldsc',GWAS=g,dataset=ds,tissue=t,annotation=label,source=str(path),
                              estimate_excel=r['Coefficient'],status='missing_raw_parameter')
                    if path.exists():
                        raw=[x for x in common.read_tsv(path) if x['Category']=='L2_0']
                        if len(raw)==1:
                            raw=raw[0];keys=['Coefficient','Coefficient_std_error','Prop._SNPs','Enrichment']
                            match=all(equal(r[key],raw[key]) for key in keys)
                            item.update(estimate_raw=raw['Coefficient'],status='match' if match else 'mismatch')
                    rows.append(item)
    finally:book.close()
    common.write_tsv(dest,rows)
    common.write_json(args.output/'tableS2_audit_summary.json',dict(
        workbook=common.fingerprint(args.table_s2),row_counts=dict(counts),
        GWAS_by_tool={k:sorted(v) for k,v in traits.items()},
        status_counts=dict(Counter((r['tool']+'_'+Path(r['source']).parent.name+'_'+r['status']) for r in rows)),
        note='Old censored CI markers may have been stripped in the spreadsheet; raw markers are preserved here.'))


def audit_sources(args):
    r=args.root/'runsR_2025';f=args.root/'runs_fgwas/runsR';l=args.ldsc_root/'runs_R'
    return [r/'Step_collect_LDSC_results_baseline_v1.2_all.R',r/'Step_collect_fgwas_results.R',
        f/'Step_prepre_GTEx_run_fgwas_20250718.R',f/'Step_prepre_TCGA_run_fgwas_20250718.R',
        l/'Step_create_eqtl_l2_GTEx_lncRNA_nominal.sh',l/'Step_create_eqtl_l2_TCGA_lncRNA_nominal.sh']


def audit(args):
    rows=[]
    for source in audit_sources(args):
        if source.exists():
            for number,line in enumerate(source.read_text().splitlines(),1):
                if any(s in line for s in ['result_folder','pass_threshold','cisQTL_nominal.txt','anno_samples','runs_command','--bimfile','--bfile']):
                    rows.append(dict(source=str(source),line=number,text=line.strip()))
    common.write_tsv(args.output/'source_audit.tsv',rows)
    common.write_json(args.output/'audit_findings.json',dict(
        old_sldsc='prep_nominal + baseline v1.2; nominal.txt SNP positions without P filtering',
        old_fgwas='pass_threshold annotations; separate lnc/PCG runs jointly containing all tissue columns',
        collector_fgwas_folder='output_fgwas_ma, not output_fgwas',
        previous_fgwas_list='CGS_no3235; old S-LDSC uses CGS_no32',
        new_models='S1 baseline+lnc, S2 baseline+PCG, S3 baseline+both; fgwas same SNP rows with one/both columns per tissue',
        new_annotation=(annotation_mode(args) if annotation_mode(args)!='nominal_p' else f'Nominal QTL P < {args.nominal_p:g}')+' projected to reference rsIDs and b38 GWAS rows',
        reference_mapping='Full dbSNP153/Ensembl b38 VCF -> unique same-primary hg19ToHg38 chain -> strict error or explicit mapping_unknown nuisance',
        unmapped_reference_mode=getattr(args,'unmapped_reference','error')))
    table_s2_audit(args)


def parse_args(argv=None,hide_stage=False):
    p=argparse.ArgumentParser(description=(
        'Numbered workflow entry point: runs its fixed stages automatically. '
        'Keep batch_nominal_all_enrichment.py and batch_joint_sldsc.py in the same scripts directory.'
        if hide_stage else __doc__))
    p.add_argument('--root',type=Path,default=Path('/media/user/TCGA_gt'))
    p.add_argument('--output',type=Path,default=Path(DEFAULT_OUTPUT))
    p.add_argument('--stage',choices=['audit','prepare','ldscores','sldsc','fgwas','collect','all'],default='audit',
                   help=argparse.SUPPRESS if hide_stage else 'Which workflow stage to execute')
    p.add_argument('--table-s2',type=Path,default=Path('input/Additional file_all/Additional file 3_TableS2_fgwas_S-LDSC.xlsx'))
    p.add_argument('--skip-table-s2-audit',action='store_true')
    p.add_argument('--dataset',choices=['GTEx','TCGA']);p.add_argument('--tissue',nargs='+');p.add_argument('--gwas',nargs='+')
    p.add_argument('--models',nargs='+',choices=list(MODELS),default=list(MODELS),
                   help='Models to run and collect (default: S1 S2 S3); use --models S3 for joint only')
    p.add_argument('--nominal-beds',type=Path);p.add_argument('--dbsnp',type=Path)
    p.add_argument('--qtl-root',type=Path,help='Parent of GTEx/TCGA full nominal QTL tables')
    threshold_group=p.add_mutually_exclusive_group()
    threshold_group.add_argument('--pass-threshold',action='store_true',help='Use preselected cisQTL_nominal.pass_threshold.txt (default), without another P cutoff')
    threshold_group.add_argument('--nominal-p',type=float,default=None,help='Alternative fixed nominal P cutoff using FULL nominal tables')
    threshold_group.add_argument('--nominal-all',action='store_true',help='Legacy unfiltered mode using --nominal-beds')
    p.add_argument('--reference-cache',type=Path,help='Reuse an old reference_map directory only after signature verification')
    p.add_argument('--reference-map',help='TSV/TSV.gz with SNP CHR BP38; {chr} placeholder allowed')
    p.add_argument('--chain',type=Path,help='hg19ToHg38 chain fallback; default ROOT/runs_fgwas/runsR/hg19ToHg38.over.chain.gz')
    p.add_argument('--unmapped-reference',choices=['error','separate'],default='error',
                   help='error: stop; separate: explicit unknown annotation adjusted in ALL S-LDSC models')
    p.add_argument('--gwas-ma',type=Path);p.add_argument('--fgwas');p.add_argument('--fgwas-k',type=int,default=5000)
    p.add_argument('--ldsc-python',default='python');p.add_argument('--ldsc',type=Path)
    p.add_argument('--bfile',type=Path);p.add_argument('--baseline',type=Path)
    p.add_argument('--weights',type=Path);p.add_argument('--frq',type=Path);p.add_argument('--print-snps',type=Path)
    p.add_argument('--jobs',type=int,default=1);p.add_argument('--threads',type=int,default=1)
    p.add_argument('--force',action='store_true');p.add_argument('--keep-fgwas-inputs',action='store_true')
    args=p.parse_args(argv)
    if args.nominal_all:args.nominal_p=None
    if not args.nominal_all and args.nominal_p is None:args.pass_threshold=True
    if args.nominal_p is not None and (not math.isfinite(args.nominal_p) or not 0<args.nominal_p<=1):p.error('Require 0 < --nominal-p <= 1')
    if min(args.jobs,args.threads,args.fgwas_k)<1:p.error('jobs/threads/fgwas-k must be positive')
    args.root=args.root.resolve();args.output=args.output.resolve()
    args.ldsc_root=args.root/'runs_LDSC';ref=args.ldsc_root/'LDSC_material/S_LDSC_reference'
    defaults=dict(nominal_beds=args.ldsc_root/'runs_R/prep_nominal',dbsnp=args.root/'runs_fgwas/dbSNP153',
        qtl_root=args.root/'NAS_5F/5F_NAS_Data4/chiangtw/20231225_TCGA_eQTL/20240509/eQTLs',
        chain=args.root/'runs_fgwas/runsR/hg19ToHg38.over.chain.gz',
        gwas_ma=args.root/'runs_SMR/gwas_ma',ldsc=args.ldsc_root/'ldsc/ldsc.py',
        bfile=ref/'1000G_phase3_plinkfiles/1000G.EUR.QC.',baseline=ref/'baseline_v1.2/baseline.',
        weights=ref/'1000G_phase3_weights_hm3_no_MHC/weights.hm3_noMHC.',frq=ref/'1000G_phase3_frq/1000G.EUR.QC.',
        print_snps=ref/'w_hm3_snplist/w_hm3_snplist.')
    for key,value in defaults.items():setattr(args,key,(getattr(args,key) or value).resolve())
    if args.qtl_root.name in ['GTEx','TCGA']:args.qtl_root=args.qtl_root.parent
    if args.reference_cache:args.reference_cache=args.reference_cache.resolve()
    return p,args


def selection_lists(args):
    folder=args.ldsc_root/'runs_R/input'
    datasets=[ds for ds in ['GTEx','TCGA'] if not args.dataset or ds==args.dataset]
    return folder/'CGS.txt', {ds:folder/f'{ds}_list.txt' for ds in datasets}


def select_contexts(args):
    gwas_list,tissue_lists=selection_lists(args)
    ids=[g for g in common.read_list(gwas_list) if g!='CGS32']
    if args.gwas:
        if set(args.gwas)-set(ids):raise ValueError('Unknown GWAS or excluded CGS32')
        ids=[g for g in ids if g in args.gwas]
    tissues=[(ds,t) for ds,path in tissue_lists.items() for t in common.read_list(path)]
    if args.tissue:
        if set(args.tissue)-{t for ds,t in tissues}:raise ValueError('Unknown tissue; TCGA uses TCGA-BLCA etc.')
        tissues=[(ds,t) for ds,t in tissues if t in args.tissue]
    return ids,tissues,[dict(dataset=ds,tissue=t,GWAS=g) for ds,t in tissues for g in ids]


def write_analysis_config(args):
    config={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items() if k not in ['stage','jobs','threads','force','keep_fgwas_inputs','ldsc_python','fgwas','table_s2','skip_table_s2_audit','reference_cache','models']}
    config['version']=VERSION
    configpath=args.output/'config.json'
    if configpath.exists() and json.loads(configpath.read_text())!=config:
        old=json.loads(configpath.read_text());new_keys={'chain','unmapped_reference'}
        changed={k for k in set(old)|set(config) if old.get(k)!=config.get(k)}
        produced_models=any(any((args.output/tool).glob('**/status.json')) for tool in ['sldsc','fgwas','ldscore_jobs'])
        if args.stage=='prepare' and changed<=new_keys and not produced_models:
            common.write_json(args.output/'config.before_mapping_fix.json',old)
        else:raise ValueError('Scientific paths/settings changed; use a new output (mapping migration allowed only before model/LD-score jobs)')
    common.write_json(configpath,config)


def main(argv=None,hide_stage=False):
    p,args=parse_args(argv,hide_stage)
    args.output.mkdir(parents=True,exist_ok=True)
    if args.stage=='collect':
        collect(args,common.read_tsv(args.output/'manifest.tsv'));return 0
    try:ids,tissues,tasks=select_contexts(args)
    except ValueError as exc:p.error(str(exc))
    manifest=args.output/'manifest.tsv'
    if manifest.exists() and common.read_tsv(manifest)!=tasks:p.error('Different selection in output; use a new output directory')
    common.write_tsv(manifest,tasks);audit(args)
    common.log(f'{len(tasks)} tissue/GWAS contexts; models: {", ".join(selected_models(args))}; validated checkpoints reused')
    if args.stage=='audit':return 0
    try:write_analysis_config(args)
    except ValueError as exc:p.error(str(exc))
    if args.stage in ['prepare','all']:project_annotations(args,tissues)
    if args.stage=='prepare':return 0
    if args.stage in ['ldscores','sldsc','all']:
        executable=shutil.which(args.ldsc_python)
        if not executable:p.error('Specify --ldsc-python /path/to/compatible/python')
        args.ldsc_python=str(Path(executable).absolute())
    if args.stage in ['sldsc','all']:
        common.check_prefix(args.baseline)
        for chrom in range(1,23):
            for path in [Path(f'{args.weights}{chrom}.l2.ldscore.gz'),Path(f'{args.frq}{chrom}.frq')]:
                if not path.is_file():raise ValueError(f'Missing shared reference input: {path}')
    if args.stage in ['fgwas','all']:
        executable=shutil.which(args.fgwas or str(args.root/'runs_fgwas/fgwas-0.3.6/src/fgwas'))
        if not executable:p.error('Specify --fgwas /path/to/fgwas')
        args.fgwas=str(Path(executable).absolute())
        # Sort/harmonize each GWAS once, before concurrent tissue jobs.
        for g in ids:sorted_gwas(args,g)
    failed=0
    if args.stage in ['ldscores','all']:
        jobs=[(ds,t,k,c) for ds,t in tissues for k in [0,1] for c in range(1,23)]
        if has_unknown_reference(args):jobs.extend(('_shared','mapping_unknown',2,c) for c in range(1,23))
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures={pool.submit(ldscore_job,args,*job):job for job in jobs}
            for future in as_completed(futures):
                status=future.result();common.log(f'LD score {futures[future]}: {status}');failed+=status=='failed'
        if failed:return 1
    for stage,fn in [('sldsc',sldsc_context),('fgwas',fgwas_context)]:
        if args.stage not in [stage,'all']:continue
        try:
            if stage=='fgwas':common.log(f'fgwas: {args.jobs} worker processes; fast gzip temporary input; validated checkpoints retained')
            failed+=run_contexts(args,stage,fn,tasks)
        finally:collect(args,tasks)
    return int(bool(failed))


def step1_inputs(output):
    """Freeze shared annotation artifacts and their real source files.
    Later tools must use the exact artifacts prepared in step 1."""
    config=json.loads((output/'config.json').read_text())
    paths=set((output/'canonical').glob('*.npz'))
    paths.update((output/'canonical').glob('*.npz.json'))
    paths.update((output/'reference_map').glob('*.npz'))
    paths.update((output/'reference_map').glob('*.npz.json'))
    paths.update((output/'prep').glob('**/*.annot.gz'))
    paths.update((output/'prep').glob('**/*.annot.gz.json'))
    for meta in (output/'canonical').glob('*.npz.json'):
        paths.update(Path(r['path']) for r in json.loads(meta.read_text())['source_files'])
    for meta in (output/'reference_map').glob('*.npz.json'):
        record=json.loads(meta.read_text());paths.add(Path(record['source']['path']))
        paths.update(Path(r['path']) for r in record.get('additional_sources',[]))
    paths.update(Path(f'{config["bfile"]}{c}.bim') for c in range(1,23))
    if not list((output/'canonical').glob('*.npz')) or not list((output/'prep').glob('**/*.annot.gz')):
        raise ValueError('Step 1 did not produce shared annotations')
    return [common.fingerprint(p) for p in sorted(paths)]


def run_step(number,stages,description,argv=None):
    cli=list(sys.argv[1:] if argv is None else argv)
    if any(s=='--stage' or s.startswith('--stage=') for s in cli):
        raise ValueError('This numbered program fixes its own stages; do not supply --stage')
    if '-h' in cli or '--help' in cli:
        print(description+'\n',flush=True)
        return main(['--stage',stages[0],*cli],hide_stage=True)
    pre=argparse.ArgumentParser(add_help=False)
    pre.add_argument('--output',type=Path,default=Path(DEFAULT_OUTPUT))
    known,_=pre.parse_known_args(cli);output=known.output.resolve()
    marker=output/'step1_complete.json'
    if number!=1:
        if not marker.exists():
            raise ValueError(f'Run step1_prepare_nominal_all_annotations.py first with the same --output: {output}')
        state=json.loads(marker.read_text())
        prepared_config=json.loads((output/'config.json').read_text())
        if state.get('config_signature')!=common.digest(prepared_config):
            raise ValueError('Shared input configuration changed; rerun step 1')
        for old in state['inputs']:
            path=Path(old['path'])
            if not path.is_file() or common.fingerprint(path)!=old:
                raise ValueError(f'Shared annotation/source changed: {path}. Rerun step 1 before running models.')
        if 'unmapped_reference' in prepared_config and not any(s=='--unmapped-reference' or s.startswith('--unmapped-reference=') for s in cli):
            cli.extend(['--unmapped-reference',prepared_config['unmapped_reference']])
        if not any(s in ['--pass-threshold','--nominal-p','--nominal-all'] or s.startswith('--nominal-p=') for s in cli):
            if prepared_config.get('pass_threshold',False):cli.append('--pass-threshold')
            elif prepared_config.get('nominal_p') is None:cli.append('--nominal-all')
            else:cli.extend(['--nominal-p',str(prepared_config['nominal_p'])])
        if 'qtl_root' in prepared_config and not any(s=='--qtl-root' or s.startswith('--qtl-root=') for s in cli):
            cli.extend(['--qtl-root',prepared_config['qtl_root']])
    else:
        marker.unlink(missing_ok=True)
    for stage in stages:
        common.log(f'Step {number}: {stage}')
        code=main(['--stage',stage,*cli],hide_stage=True)
        if code:return code
    state=dict(step=number,stages=list(stages),
               config_signature=common.digest(json.loads((output/'config.json').read_text())))
    if number==1:state['inputs']=step1_inputs(output)
    common.write_json(output/f'step{number}_complete.json',state)
    return 0


if __name__=='__main__':
    try:raise SystemExit(main())
    except (OSError,ValueError,KeyError) as exc:
        common.log(f'ERROR: {exc}');raise SystemExit(1)
