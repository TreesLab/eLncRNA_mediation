"""Acquire prespecified GRCh38 loci from indexed IGSR VCFs using real genotypes."""
import argparse
import csv
import hashlib
import json
import subprocess
import urllib.request
from pathlib import Path

BASE=('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/'
      '1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/')
PANEL=('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/'
       'integrated_call_samples_v3.20130502.ALL.panel')

def main():
    p=argparse.ArgumentParser(); p.add_argument('--regions',required=True,
        help='Tab-delimited chrom,start,end with header; GRCh38, 1-based inclusive coordinates')
    p.add_argument('--out',required=True); p.add_argument('--population',default='EUR')
    a=p.parse_args(); out=Path(a.out); out.parent.mkdir(parents=True,exist_ok=True)
    regions=list(csv.DictReader(open(a.regions,encoding='utf-8'),delimiter='\t'))
    if not regions: raise ValueError('At least one prespecified region is required')
    panel=urllib.request.urlopen(PANEL,timeout=60).read(); out.with_suffix('.panel.tsv').write_bytes(panel)
    samples=[r.split()[0] for r in panel.decode().splitlines()[1:] if len(r.split())>2 and
             (r.split()[1]==a.population or r.split()[2]==a.population)]
    if not samples: raise ValueError('Unknown 1000 Genomes population/superpopulation')
    samplefile=out.with_suffix('.samples.txt'); samplefile.write_text('\n'.join(samples)+'\n')
    parts=[]; sources=[]
    for chrom in sorted({r['chrom'] for r in regions},key=int):
        if chrom not in {str(i) for i in range(1,23)}: raise ValueError('Autosomes 1..22 only')
        rp=out.with_suffix(f'.chr{chrom}.regions.tsv')
        rp.write_text(''.join(f'{chrom}\t{r["start"]}\t{r["end"]}\n' for r in regions if r['chrom']==chrom))
        url=BASE+f'ALL.chr{chrom}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz'
        part=out.with_suffix(f'.chr{chrom}.vcf.gz')
        cmd=['bcftools','view','-R',str(rp),'-S',str(samplefile),'-m2','-M2','-v','snps','-Oz','-o',str(part),url]
        subprocess.run(cmd,check=True); subprocess.run(['bcftools','index','-f','-t',str(part)],check=True)
        parts.append(str(part)); sources.append(dict(url=url,sha256=hashlib.sha256(part.read_bytes()).hexdigest()))
    subprocess.run(['bcftools','concat','-a','-Oz','-o',str(out),*parts],check=True)
    subprocess.run(['bcftools','index','-f','-t',str(out)],check=True)
    out.with_suffix('.provenance.json').write_text(json.dumps(dict(assembly='GRCh38',population=a.population,
        sample_count=len(samples),regions=regions,sources=sources,
        sha256=hashlib.sha256(out.read_bytes()).hexdigest(),
        usage='https://www.internationalgenome.org/data/'),indent=2))
    print(out)

if __name__=='__main__': main()
