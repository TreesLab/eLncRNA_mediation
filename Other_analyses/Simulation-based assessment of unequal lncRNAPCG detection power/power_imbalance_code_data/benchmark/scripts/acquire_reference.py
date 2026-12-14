"""Download an explicitly small real IGSR GRCh38 fixture; never invent genotypes."""
import argparse
import gzip
import hashlib
import io
import json
import urllib.request
from pathlib import Path

URL = ('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/'
       '1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/'
       'ALL.chr22.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz')
PANEL = ('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/'
         'integrated_call_samples_v3.20130502.ALL.panel')

def acquire(out, variants=1200):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    panel = urllib.request.urlopen(PANEL, timeout=60).read()
    out.with_suffix('.panel.tsv').write_bytes(panel)
    eur = {r.split()[0] for r in panel.decode().splitlines()[1:]
           if len(r.split()) >= 3 and r.split()[2] == 'EUR'}
    count = scanned = 0
    with urllib.request.urlopen(URL, timeout=90) as remote:
        with io.TextIOWrapper(gzip.GzipFile(fileobj=remote), encoding='utf-8') as src:
            with out.open('w', encoding='utf-8', newline='\n') as dst:
                for line in src:
                    if line.startswith('##'):
                        dst.write(line)
                        continue
                    fields = line.rstrip().split('\t')
                    if line.startswith('#CHROM'):
                        selected = [i for i, s in enumerate(fields[9:]) if s in eur]
                        samples = [fields[9+i] for i in selected]
                        assert len(samples) >= 400
                        dst.write('\t'.join(fields[:9] + samples) + '\n')
                        continue
                    scanned += 1
                    if len(fields[3]) != 1 or len(fields[4]) != 1 or ',' in fields[4]:
                        continue
                    fmt = fields[8].split(':')
                    if 'GT' not in fmt:
                        continue
                    gtidx = fmt.index('GT')
                    gt = [fields[9+i].split(':')[gtidx].replace('|', '/') for i in selected]
                    if any(g not in ('0/0','0/1','1/0','1/1') for g in gt):
                        continue
                    af = sum(int(g[0])+int(g[2]) for g in gt)/(2*len(gt))
                    if min(af, 1-af) < .05:
                        continue
                    # INFO is left intact, GT is the observed hard call, not a simulated dosage.
                    dst.write('\t'.join(fields[:8]+['GT']+gt)+'\n')
                    count += 1
                    if count == variants:
                        break
    if count != variants:
        raise RuntimeError(f'Only obtained {count} of {variants} requested SNPs')
    metadata = dict(url=URL, panel_url=PANEL, assembly='GRCh38', superpopulation='EUR',
                    samples=len(samples), variants=count, scanned_variants=scanned,
                    sha256=hashlib.sha256(out.read_bytes()).hexdigest(),
                    scope='Small contiguous chr22 TECHNICAL fixture; not a whole-genome benchmark',
                    usage='Public IGSR data; comply with https://www.internationalgenome.org/data/',
                    ascertainment='First common complete biallelic SNPs in coordinate order; not random loci')
    out.with_suffix('.provenance.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    print(json.dumps(metadata), flush=True)

if __name__ == '__main__':
    p=argparse.ArgumentParser(); p.add_argument('--out', default='example/real_chr22.vcf')
    p.add_argument('--variants', type=int, default=1200)
    a=p.parse_args(); acquire(a.out,a.variants)
