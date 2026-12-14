"""Prespecified multi-autosome real-genotype panel; outcome-independent coordinate thinning."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import subprocess
import sys
import urllib.request
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from bench.common import sha
from bench.genotypes import load_vcf,write_vcf
from scripts.acquire_regions import BASE,PANEL

REGIONS=[(1,30),(2,40),(3,50),(4,60),(5,70),(6,80),(7,90),(8,100),
         (9,110),(10,40),(11,50),(12,60),(13,70),(14,80),(15,40),(16,50),
         (17,60),(18,30),(19,40),(20,30),(21,30),(22,30),(1,150),(2,180)]

def main():
    p=argparse.ArgumentParser(); p.add_argument('--outdir',required=True)
    p.add_argument('--per-region',type=int,default=100); p.add_argument('--workers',type=int,default=4)
    a=p.parse_args(); out=Path(a.outdir); out.mkdir(parents=True,exist_ok=True)
    panel=urllib.request.urlopen(PANEL,timeout=60).read(); (out/'samples.panel.tsv').write_bytes(panel)
    samples=[r.split()[0] for r in panel.decode().splitlines()[1:] if len(r.split())>2 and r.split()[2]=='EUR']
    sf=out/'samples.EUR.txt'; sf.write_text('\n'.join(samples)+'\n')
    with (out/'regions.tsv').open('w') as f:
        f.write('region_id\tchrom\tstart\tend\n')
        for i,(ch,mb) in enumerate(REGIONS): f.write(f'R{i+1:02d}\t{ch}\t{mb*1000000}\t{(mb+2)*1000000-1}\n')
    def one(item):
        i,(chrom,mb)=item; region=f'{chrom}:{mb*1000000}-{(mb+2)*1000000-1}'
        path=out/f'R{i+1:02d}.common.vcf.gz'; done=out/f'R{i+1:02d}.download.json'
        if path.exists() and done.exists(): return path
        url=BASE+f'ALL.chr{chrom}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz'
        with (out/f'R{i+1:02d}.download.log').open('w') as log:
            first=subprocess.Popen(['bcftools','view','-r',region,'-S',str(sf),'-m2','-M2','-v','snps','-Ou',url],stdout=subprocess.PIPE,stderr=log)
            second=subprocess.run(['bcftools','view','-q','0.05:minor','-i','F_MISSING=0','-Oz','-o',str(path)],stdin=first.stdout,stderr=log)
            first.stdout.close(); code=first.wait()
            if code or second.returncode: raise RuntimeError(f'Download failed for {region}: see {log.name}')
        subprocess.run(['bcftools','index','-f','-t',str(path)],check=True)
        done.write_text(json.dumps(dict(region=region,url=url,sha256=sha(path))))
        print(f'Downloaded {region}',flush=True); return path
    with ThreadPoolExecutor(max_workers=a.workers) as executor:
        files=list(executor.map(one,enumerate(REGIONS)))
    parts=[]; annotations=[]; manifest=[]
    for i,path in enumerate(files):
        G,V,ids,meta=load_vcf(path)
        if len(V)<a.per_region: raise ValueError(f'{path}: only {len(V)} common complete SNPs, need {a.per_region}')
        # Coordinate-order quantiles, independent of LD bins, expression, truth, or method performance.
        selected=np.linspace(0,len(V)-1,a.per_region,dtype=int)
        v=V.iloc[selected].copy(); v['region_id']=f'R{i+1:02d}'
        part=out/f'R{i+1:02d}.selected.vcf'; write_vcf(part,G[selected],v,ids,meta)
        packed=Path(str(part)+'.gz')
        subprocess.run(['bcftools','view','--no-version','-Oz','-o',str(packed),str(part)],check=True)
        subprocess.run(['bcftools','index','-f','-t',str(packed)],check=True); parts.append(str(packed))
        annotations.append(v)
        manifest.append(dict(region_id=f'R{i+1:02d}',eligible_common_snps=len(V),selected=len(v),source=path.name,sha256=sha(path)))
    combined=out/'reference.GRCh38.vcf.gz'
    subprocess.run(['bcftools','concat','-a','-Ov','-o',str(out/'panel.unsorted.vcf'),*parts],check=True)
    subprocess.run(['bcftools','sort','-Oz','-o',str(combined),str(out/'panel.unsorted.vcf')],check=True)
    subprocess.run(['bcftools','index','-f','-t',str(combined)],check=True)
    import pandas as pd
    pd.concat(annotations,ignore_index=True).to_csv(out/'reference.snps.tsv',sep='\t',index=False)
    result=dict(assembly='GRCh38',population='EUR',samples=len(samples),regions=manifest,
        selection='100 coordinate-order quantile common complete SNPs per prespecified 2-Mb region',
        expression_or_method_results_used=False,panel_sha256=sha(combined))
    (out/'reference.provenance.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(dict(panel=str(combined),samples=len(samples),variants=sum(r['selected'] for r in manifest))),flush=True)

if __name__=='__main__': main()
