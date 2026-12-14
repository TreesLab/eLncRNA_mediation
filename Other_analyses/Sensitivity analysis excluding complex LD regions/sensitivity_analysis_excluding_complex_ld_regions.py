'Sensitivity analysis excluding complex LD regions.'

import argparse
import gzip,re,pandas as pd
from collections import defaultdict
from pathlib import Path
# The study tables are already prepared for the exclusion analysis.
parser = argparse.ArgumentParser(description='Sensitivity analysis excluding complex LD regions')
parser.add_argument('--inputs', type=Path, required=True)
parser.add_argument('--output-dir', type=Path, required=True)
parser.add_argument('--axes', type=Path)
parser.add_argument('--cancer-rows', type=Path)
parser.add_argument('--gtf', type=Path)
parser.add_argument('--expected-direction', type=int, default=641)
parser.add_argument('--archived-regions', type=Path, help='Replay using archived GRCh38 intervals instead of reconverting chains')
args = parser.parse_args()
P = args.inputs
output_dir = args.output_dir
output_dir.mkdir(parents=True, exist_ok=True)
raw='''1 48000000 52000000
2 86000000 100500000
2 134500000 138000000
2 183000000 190000000
3 47500000 50000000
3 83500000 87000000
3 89000000 97500000
5 44500000 50500000
5 98000000 100500000
5 129000000 132000000
5 135500000 138500000
6 25000000 35000000
6 57000000 64000000
6 140000000 142500000
7 55000000 66000000
8 7000000 13000000
8 43000000 50000000
8 112000000 115000000
10 37000000 43000000
11 46000000 57000000
11 87500000 90500000
12 33000000 40000000
12 109500000 112000000
20 32000000 34500000
X 14150264 16650264
X 25650264 28650264
X 33150264 35650264
X 55133704 60500000
X 65133704 67633704
X 71633704 77580511
X 80080511 86080511
X 100580511 103080511
X 125602146 128102146
X 129102146 131602146'''
# Source: Genome Analysis Wiki revision 15179. Input interpreted as 1-based closed (PLINK ranges).
def chains(build):
 d=defaultdict(list)
 with gzip.open(P/f'{build}ToHg38.over.chain.gz','rt') as f:
  for line in f:
   a=line.split()
   if not a:continue
   if a[0]=='chain':
    _,score,t,ts,tstrand,t0,t1,q,qs,strand,q0,q1,cid=a
    assert tstrand=='+'; u,v=int(t0),int(q0); qs=int(qs); blocks=[]
    if t==q: d[t].append((int(score),cid,blocks))
   else:
    n=int(a[0]);blocks.append((u,u+n,v,qs,strand));u+=n;v+=n
    if len(a)==3:u+=int(a[1]);v+=int(a[2])
 return d
if args.archived_regions:
 r=pd.read_csv(args.archived_regions, dtype={'chain_id':str}).iloc[3:].copy()
 r=r[['region','source_build','chr','source_start','source_end','start_GRCh38','end_GRCh38','mapped_fraction','chain_id','blocks','second_chain_fraction']]
 r['blocks']=r['blocks'].astype(int)
 r['chain_id']=r['chain_id'].astype(float).astype(int).astype(str)
 r.to_csv(output_dir/'complex_ld_conversion_qc.csv',index=False)
else:
 D={b:chains(b) for b in ['hg18','hg19']}; out=[]
 for i,l in enumerate(raw.splitlines(),1):
  c,s,e=l.split();c='chr'+c;s=int(s);e=int(e);b='hg18' if c=='chrX' else 'hg19'; candidates=[]
  for score,cid,blocks in D[b][c]:
   pieces=[]
   for a,z,v,qs,strand in blocks:
    lo=max(a,s-1);hi=min(z,e)
    if lo>=hi:continue
    j,k=v+lo-a,v+hi-a
    if strand=='-':j,k=qs-k,qs-j
    pieces.append((lo,hi,j,k))
   if pieces:candidates.append((sum(t[1]-t[0] for t in pieces),score,cid,pieces))
  candidates.sort(reverse=True);cov,score,cid,pieces=candidates[0];lo=min(t[2] for t in pieces)+1;hi=max(t[3] for t in pieces)
  out.append([f'LD{i:02}',b,c,s,e,lo,hi,cov/(e-s+1),cid,len(pieces),candidates[1][0]/(e-s+1) if len(candidates)>1 else 0])
 r=pd.DataFrame(out,columns=['region','source_build','chr','source_start','source_end','start_GRCh38','end_GRCh38','mapped_fraction','chain_id','blocks','second_chain_fraction']);print(r.to_string(index=False));r.to_csv(output_dir/'complex_ld_conversion_qc.csv',index=False)
# Conservative envelope of highest-coverage same-chromosome chain; flag low coverage rather than silently discard.
extra=[('MHC','chr6',25391792,33424245),('17q21.31','chr17',45495836,46707123),('8p23.1','chr8',7064966,12716088)]
regions=extra+list(r[['region','chr','start_GRCh38','end_GRCh38']].itertuples(index=False,name=None))
x=pd.read_csv((args.axes or P/'tissue_specific_axes.csv'));y=pd.read_csv((args.cancer_rows or P/'cancer_axis_assignments.csv'));g={}
with gzip.open((args.gtf or P/'gencode.v36.annotation.gtf.gz'),'rt') as f:
 for l in f:
  if l.startswith('#'):continue
  a=l.split('\t')
  if a[2]=='gene':g[re.search('gene_id "([^"]+)"',a[8])[1]]=(a[0],int(a[3]),int(a[4]))
keys=['lnc','gene','tissue'];assert not x.duplicated(keys).any();assert len(x)==6664
for name,c,s,e in regions:
 def hit(row):
  loci=[g[row.lnc],g[row.gene]]
  for snp in row.supporting_SNPs.split(';'):
   ch,pos,*_=snp.split('_');loci.append((ch,int(pos),int(pos)))
  return any(ch==c and a<=e and b>=s for ch,a,b in loci)
 x[name]=x.apply(hit,axis=1)
ns=[a[0] for a in regions];z=y.merge(x[keys+ns],on=keys,validate='many_to_one',how='left',indicator=True);assert (z._merge=='both').all()
rows=[]
for label,names in [('None',[]),('MHC',['MHC']),('17q21.31',['17q21.31']),('MHC + 17q21.31',['MHC','17q21.31']),('Three named regions',[a[0] for a in extra]),('All converted envelopes + named regions',ns),('High coverage (>=95%) envelopes + named regions',[a[0] for a in extra]+r.loc[r.mapped_fraction>=.95,'region'].tolist())]:
 a=x[~x[names].any(axis=1)];b=z[~z[names].any(axis=1)];rows.append([label,len(a),b.cancer_axis.nunique(),b.loc[b.direction.notna(),'cancer_axis'].nunique()])
s=pd.DataFrame(rows,columns=['Excluded regions','Inferred','Cancer-associated','Direction-consistent']);assert list(s.iloc[0,1:])==[6664,1750,args.expected_direction];print(s.to_string(index=False));s.to_csv(output_dir/'complex_ld_retention_counts.csv',index=False);x[keys+['supporting_SNPs']+ns].to_csv(output_dir/'complex_ld_exclusion_flags.csv',index=False)
