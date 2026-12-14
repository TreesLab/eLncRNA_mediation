"""Read-only preparation of the 6,664 originally reported axes. No source changes."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'python_deps'))
import numpy as np,pandas as pd,openpyxl
import csv,gzip,zipfile,io,json,re,collections,bisect
BASE = Path(os.environ.get('CONFOUND_INPUT_DIR', str(ROOT / 'inputs')))
ADD = Path(os.environ.get('CONFOUND_ADDITIONAL_FILES', str(BASE / 'additional_files')))
CACHE=ROOT/'cache';RES=ROOT/'results'
def norm(x):return re.sub('[^a-z0-9]','',str(x).lower().replace('tcga-',''))
def donor(x):return '-'.join(x.split('-')[:2]) if x.startswith('GTEX') else x[:12]
def save(df,name):df.to_csv(RES/name,sep='\t',index=False)

def source_tables():
 w=openpyxl.load_workbook(ADD/'Additional file 4_TableS3_All_trios_BN_PCT_bidirectional.xlsx',read_only=True,data_only=True)
 axes=[]
 for r in w['BN+PCT+bidirectional inference'].iter_rows(min_row=6,max_col=20,values_only=True):
  if r[8]==1:axes.append(dict(tissue=r[4],key=norm(r[4]),L=r[0],L_symbol=r[1],E=r[2],E_symbol=r[3],original_A=r[5],original_B=r[6],original_dual_consistent=r[11]))
 a=pd.DataFrame(axes).drop_duplicates(['key','L','E']);assert len(a)==6664,len(a)
 a['axis_id']=['AX%05d'%(i+1) for i in range(len(a))];allowed={(r.key,r.L,r.E):r.axis_id for r in a.itertuples()}
 tr=[]
 for branch,sn in [('A','lncQTL_eLncRNA_eGene'),('B','eQTL_eGene_eLncRNA')]:
  for r in w[sn].iter_rows(min_row=3,max_col=18,values_only=True):
   if not r[0] or not r[3] or not r[5]:continue
   L,E=(r[3],r[5]) if branch=='A' else (r[5],r[3]);k=norm(r[0]);ax=allowed.get((k,L,E))
   if ax:tr.append(dict(axis_id=ax,key=k,tissue=r[0],branch=branch,SNP=r[1],original_SNP=r[2],L=L,E=E,original_bn=r[10],original_rho=r[11],original_p=r[12],original_partial_rho=r[14],original_partial_p=r[15],original_passed_model=r[17]))
  print('SOURCE_BRANCH',branch,len(tr),flush=True)
 w.close();t=pd.DataFrame(tr);assert not t.duplicated(['axis_id','branch']).any()
 save(a,'original_axes.tsv');save(t,'original_trios.tsv')
 w=openpyxl.load_workbook(ADD/'Additional file 6_TableS5_Tiered eLncRNA-eGene-cancer axes_new.xlsx',read_only=True,data_only=True)
 tiers=[];coords={}
 for r in w['Tiered axes'].iter_rows(min_row=4,max_col=71,values_only=True):
  if not r[0] or not r[6] or not r[12]:continue
  for offset in [0,6]:
   if r[offset+2] is not None and r[offset+3] is not None:coords[r[offset]]=dict(gene=r[offset],symbol=r[offset+1],chrom=str(r[offset+2]).removeprefix('chr'),start=int(r[offset+3]),end=int(r[offset+4]),strand=r[offset+5])
  ax=allowed.get((norm(r[12]),r[0],r[6]))
  if ax:tiers.append(dict(axis_id=ax,key=norm(r[12]),L=r[0],E=r[6],cancer=r[14],original_pair_rho=r[15],cancer_axis=r[55],evidence_tier=r[56],direction_tier=r[61],consistency_type=r[62]))
 w.close();save(pd.DataFrame(tiers),'original_tiers.tsv');save(pd.DataFrame(coords.values()),'gene_coordinates_hg38.tsv')
 print('AXES',len(a),'TRIOS',len(t),'COORDS',len(coords),'TIERS_ROWS',len(tiers),flush=True)
 return a,t

def covariates():
 for zn in ['TCGA_covariates.zip','GTEx_covariates.zip']:
  with zipfile.ZipFile(BASE/zn) as z:
   for n in z.namelist():
    if not n.endswith('.txt'):continue
    key=norm(Path(n).name.split('.v8')[0].split('.cov')[0]);df=pd.read_csv(z.open(n),sep='\t',index_col=0).T
    df.index=df.index.astype(str);df.to_csv(CACHE/(key+'.cov.tsv'),sep='\t')

def expression(a):
 needs={k:set(d.L)|set(d.E) for k,d in a.groupby('key')}
 # Preserve all candidate competing mediators and independent tuft markers where present.
 special={'COLCA1','POU2AF2','POU2AF3','C11orf53','COLCA2','POU2F3','TRPM5','AVIL','GFI1B','DCLK1','IL17RB','SOX9'}
 with zipfile.ZipFile(BASE/'TCGA_tpm_lnc.zip') as zl,zipfile.ZipFile(BASE/'TCGA_tpm_pc.zip') as zp:
  tcga_keys={norm(Path(n).name.split('.tpm')[0]) for n in zl.namelist() if n.endswith('.txt')}
  for k in sorted(x for x in needs if x in tcga_keys):
   if (CACHE/(k+'.expr.npz')).exists():continue
   vals={};samples=None
   for z in [zl,zp]:
    n=next(n for n in z.namelist() if norm(Path(n).name.split('.tpm')[0])==k)
    with io.TextIOWrapper(z.open(n)) as f:
     h=f.readline().rstrip().split('\t');ss=h[1:]
     if samples is not None:assert samples==ss
     samples=ss
     for l in f:
      gene=l.split('\t',1)[0]
      if gene in needs[k]:vals[gene]=np.asarray(l.rstrip().split('\t')[1:],float)
   genes=sorted(vals);np.savez_compressed(CACHE/(k+'.expr.npz'),X=np.array([vals[g] for g in genes]),genes=genes,samples=samples,symbols=['']*len(genes))
   print('EXPR',k,len(genes),'missing',len(needs[k]-vals.keys()),flush=True)
 for zn in ['GTEx_tpm_1.zip','GTEx_tpm_2.zip','GTEx_tpm_3.zip']:
  with zipfile.ZipFile(BASE/zn) as z:
   for n in z.namelist():
    if not n.endswith('.gz'):continue
    k=norm(Path(n).name.removeprefix('gene_tpm_2017-06-05_v8_').removesuffix('.gct.gz'))
    # Filename canonicalization based on provided inventory rather than guessing annotations.
    candidates=[v for v in needs if norm(Path(n).name).startswith(v)]
    if k not in needs and len(candidates)==1:k=candidates[0]
    if k not in needs:print('UNRECOGNIZED_EXPR',n,k,flush=True);continue
    if (CACHE/(k+'.expr.npz')).exists():
     old=np.load(CACHE/(k+'.expr.npz'))
     if 'source_gene_ids' in old:continue
    vals={};symbols={};source_ids={};stable_needed={g.split('.')[0]:g for g in needs[k]}
    with gzip.open(z.open(n),'rt') as f:
     f.readline();f.readline();h=f.readline().rstrip().split('\t');ix=[i for i,x in enumerate(h) if x.startswith('GTEX-')];samples=[h[i] for i in ix]
     for l in f:
      v=l.rstrip().split('\t');source_g=v[1];sym=v[2]
      if '_PAR_Y' in source_g:continue
      g=stable_needed.get(source_g.split('.')[0],source_g)
      if g in needs[k] or sym in special:
       assert g not in vals,(k,g,'ambiguous stable Ensembl ID')
       vals[g]=np.asarray([v[i] for i in ix],float);symbols[g]=sym;source_ids[g]=source_g
    genes=sorted(vals);np.savez_compressed(CACHE/(k+'.expr.npz'),X=np.array([vals[g] for g in genes]),genes=genes,samples=samples,symbols=[symbols[g] for g in genes],source_gene_ids=[source_ids[g] for g in genes])
    print('EXPR',k,len(genes),'missing',len(needs[k]-vals.keys()),flush=True)

def genotypes(t):
 with zipfile.ZipFile(BASE/'genotyped data_subset.zip') as z:
  for n in z.namelist():
   k=norm(Path(n).name.removesuffix('.vcf.gz'));d=t[t.key==k];lookup={str(r.SNP):r.SNP for r in d.itertuples()};lookup.update({str(r.original_SNP):r.SNP for r in d.itertuples()});vals={}
   with gzip.open(z.open(n),'rt') as f:
    for l in f:
     if l.startswith('##'):continue
     v=l.rstrip().split('\t')
     if l.startswith('#CHROM'):samples=v[9:];continue
     snp=lookup.get(v[2]) or lookup.get('chr'+v[0].removeprefix('chr')+'_'+v[1]+'_'+v[3]+'_'+v[4])
     if snp:
      x=np.array([np.nan if '.' in g.split(':')[0] else sum(map(int,re.split('[|/]',g.split(':')[0]))) for g in v[9:]],float)
      if snp in vals:assert np.array_equal(vals[snp],x,equal_nan=True)
      vals[snp]=x
   snps=sorted(vals);np.savez_compressed(CACHE/(k+'.geno.npz'),G=np.array([vals[g] for g in snps]),snps=snps,samples=samples)
   assert set(d.SNP)<=vals.keys(),k
   print('GENO',k,len(snps),flush=True)

def composition():
 attrs=pd.read_csv(BASE/'GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt',sep='\t',low_memory=False).set_index('SAMPID')
 chosen=['Data4.csv','Data5.csv','Data6.csv','Data7.csv','Data8.csv','Data10.csv','Data11.csv','Data12.csv','Data13.csv','Data15.csv','Data16.csv']
 zp=BASE/'GTEx cell composition/Cellular deconvolution of GTEx tissues powers discovery of disease and cell-type associated regulatory variants/Data4_17.zip'
 info=[]
 with zipfile.ZipFile(zp) as z:
  for n in chosen:
   df=pd.read_csv(z.open(n));df=df.set_index('Input.Sample');df=df.drop(columns=['P.value']);df.columns=['cell_'+x for x in df.columns]
   tissue=attrs.reindex(df.index).SMTSD
   for ts,idx in tissue.groupby(tissue).groups.items():
    k=norm(ts);part=df.loc[idx];part.index=[donor(x) for x in part.index]
    assert not part.index.duplicated().any(),(n,ts)
    part.to_csv(CACHE/(k+'.cells.tsv'),sep='\t');info.append(dict(key=k,tissue=ts,file=n,n_samples=len(part),cell_types=';'.join(part.columns)))
 save(pd.DataFrame(info),'cell_composition_sources.tsv')
 # ESTIMATE primary composition scores; CIBERSORT is retained for descriptive coverage,
 # avoiding 22 proportions plus total purity and highly overlapping immune scores.
 df=pd.read_csv(BASE/'TCGA_ESTIMATE_scores.csv').set_index('Patient_ID')[['StromalScore','ImmuneScore']]
 p=pd.read_csv(BASE/'TCGA ABSOLUTE purity/TCGA_mastercalls.abs_tables_JSedit.fixed.txt',sep='\t')
 p=p[(p['call status']=='called') & p['array'].str[13:15].eq('01')].copy();p['pid']=p['array'].str[:12]
 pp=p.groupby('pid').purity.agg(['min','max','mean']);pp=pp[np.isclose(pp['min'],pp['max'])]
 df=df.join(pp['mean'].rename('ABSOLUTE_purity'));df.to_csv(CACHE/'tcga.extra.tsv',sep='\t')
 st=pd.read_csv(BASE/'TCGASubtype.20170308.tsv',sep='\t',keep_default_na=False)
 st=st[(st['pan.samplesID'].str.len()==12)|(st['pan.samplesID'].str[13:15]=='01')].copy();st['pid']=st['pan.samplesID'].str[:12]
 # Only non-conflicting observed mRNA subtype labels, not a missing-category surrogate.
 st=st[~st.Subtype_mRNA.isin(['','NA','N/A','Not Available'])]
 labs=st.groupby('pid').Subtype_mRNA.agg(lambda x: next(iter(set(x))) if len(set(x))==1 else np.nan).dropna()
 labs.to_csv(CACHE/'tcga.subtypes.tsv',sep='\t')

if __name__=='__main__':
 a,t=source_tables();covariates();composition();genotypes(t);expression(a)
 print('PREPARATION_COMPLETE',flush=True)
