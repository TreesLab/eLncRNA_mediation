import numpy as np
import pandas as pd
from .common import open_text, run

def load_vcf(path):
    metadata, variants, calls = [], [], []
    with open_text(path) as f:
        for line in f:
            if line.startswith('##'):
                metadata.append(line.rstrip()); continue
            v=line.rstrip().split('\t')
            if line.startswith('#CHROM'):
                samples=v[9:]; continue
            if not line.strip():
                continue
            if len(v[3])!=1 or len(v[4])!=1 or ',' in v[4]:
                continue
            if 'GT' not in v[8].split(':'):
                raise ValueError('GT hard calls required for original PCT; DS-only VCF needs a documented calling policy')
            idx=v[8].split(':').index('GT')
            dosage=[]
            for cell in v[9:]:
                gt=cell.split(':')[idx].replace('|','/').split('/')
                dosage.append(sum(map(int,gt)) if len(gt)==2 and all(x in ('0','1') for x in gt) else np.nan)
            # Conservative complete-case SNP eligibility avoids the source PCT -1 missing sentinel.
            if np.isnan(dosage).any():
                continue
            # IGSR GRCh38 contains missing rsIDs. Preserve the original field in the annotation,
            # and give only those missing IDs a coordinate/allele key for downstream joins.
            identifier=v[2] if v[2]!='.' else f'{v[0]}:{v[1]}:{v[3]}:{v[4]}'
            variants.append((v[0], int(v[1]), identifier, v[3], v[4],v[2])); calls.append(dosage)
    frame=pd.DataFrame(variants, columns=['chrom','pos','snp_id','ref','alt','original_snp_id'])
    if not calls or frame.snp_id.duplicated().any() or len(set(samples))!=len(samples):
        raise ValueError('Empty VCF or duplicate SNP/sample IDs')
    return np.asarray(calls,dtype=np.int8),frame,samples,metadata

def normalize_input(config, out):
    path=str(config['path'])
    if config['format']=='plink':
        import shutil
        import json
        from pathlib import Path
        from .common import sha
        provenance={}
        for suffix in ['.bed','.bim','.fam']:
            original=Path(path+suffix); provenance[suffix]=dict(path=str(original),sha256=sha(original))
            if suffix!='.bed': shutil.copyfile(original,out/('original_input'+suffix))
        (out/'plink_source_metadata.json').write_text(json.dumps(provenance,indent=2))
        dest=out/'input'
        run(['plink','--bfile',path,'--keep-allele-order','--recode','vcf-iid','--out',dest],out/'convert.log')
        return str(dest)+'.vcf'
    if config['format']=='bcf':
        dest=out/'input.vcf'
        run(['bcftools','view','--no-version','-Ov','-o',dest,path],out/'convert.log')
        return dest
    return path

def standardize(x):
    sd=np.std(x,ddof=1)
    if sd==0:
        raise ValueError('Monomorphic predictor')
    return (x-np.mean(x))/sd

def hwe_exact(gt):
    """Wigginton conditional exact HWE test (probability ordering, not chi-square)."""
    counts=np.bincount(gt,minlength=3); homr,homc=sorted((int(counts[0]),int(counts[2])))
    het=int(counts[1]); rare=2*homr+het; n=int(counts.sum())
    probabilities=np.zeros(rare+1)
    mid=int(rare*(2*n-rare)/(2*n))
    if (mid%2)!=(rare%2): mid+=1
    probabilities[mid]=1.; total=1.
    h=mid; r=(rare-mid)//2; c=n-h-r
    while h>=2:
        probabilities[h-2]=probabilities[h]*h*(h-1)/(4*(r+1)*(c+1))
        total+=probabilities[h-2]; h-=2; r+=1; c+=1
    h=mid; r=(rare-mid)//2; c=n-h-r
    while h<=rare-2:
        probabilities[h+2]=probabilities[h]*4*r*c/((h+2)*(h+1))
        total+=probabilities[h+2]; h+=2; r-=1; c-=1
    probabilities/=total
    return min(1.,float(probabilities[probabilities<=probabilities[het]+1e-12].sum()))

def choose_ld_pair(G, variants, target, rng, tolerance=.1):
    # Observed LD is selected, never manufactured or altered.
    for i in rng.permutation(G.shape[0]):
        pool=np.flatnonzero((variants.chrom==variants.iloc[i].chrom) &
                            (abs(variants.pos-variants.iloc[i].pos)<=1_000_000))
        pool=pool[pool!=i]
        if not len(pool):
            continue
        x=standardize(G[i]); Z=np.array([standardize(G[j]) for j in pool])
        r2=((Z@x)/(G.shape[1]-1))**2
        good=np.flatnonzero(abs(r2-target)<=tolerance)
        if len(good):
            k=rng.choice(good); return int(i),int(pool[k]),float(r2[k])
    raise ValueError(f'No real SNP pair in requested LD bin {target} ± {tolerance}; supply broader genotype regions')

def write_vcf(path,G,variants,samples,metadata):
    with open(path,'w',encoding='utf-8',newline='\n') as f:
        # Keep original reference/contig and source lines; output GT-only unphased calls.
        for line in metadata:
            if not line.startswith(('##FORMAT','##INFO','##FILTER')):
                f.write(line+'\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Observed diploid genotype">\n')
        f.write('\t'.join(['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT']+list(samples))+'\n')
        for row,gt in zip(variants.itertuples(index=False),G):
            f.write('\t'.join([row.chrom,str(row.pos),row.snp_id,row.ref,row.alt,'.','PASS','.','GT']+
                               [('0/0','0/1','1/1')[int(v)] for v in gt])+'\n')
