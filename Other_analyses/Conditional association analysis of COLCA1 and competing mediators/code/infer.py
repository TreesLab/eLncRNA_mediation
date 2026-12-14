import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
import sys,json,subprocess,collections
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'python_deps'))
import numpy as np,pandas as pd
from scipy.stats import rankdata,norm as normal,t as tdist
from scipy.linalg import qr
from prepare import CACHE,RES,donor
R = Path(os.environ.get('CONFOUND_RSCRIPT', 'Rscript'))
R_LIBRARY=Path(os.environ.get('CONFOUND_R_LIBRARY',str(ROOT/'r_lib')))
TCGA={'blca','brca','cesc','coad','hnsc','kirp','lgg','lihc','luad','lusc','ov','prad','sarc','stad','thca','ucec'}
def intnorm(x):return normal.ppf((rankdata(x,axis=1)-.5)/x.shape[1])
def design(df,continuous_age=False):
 parts=[]
 for c in df:
  numeric=pd.to_numeric(df[c],errors='coerce')
  if continuous_age and c=='Age':
   parts.append(numeric.to_numpy(float)[:,None]);continue
  if numeric.notna().all():parts.append(numeric.to_numpy(float)[:,None])
  else:parts.append(pd.get_dummies(df[c],drop_first=True,dtype=float).to_numpy())
 return np.column_stack([np.ones(len(df))]+parts)
def basis(c):
 c=np.asarray(c,float);s=np.std(c,axis=0);s[s==0]=1;c=c/s
 q,r,p=qr(c,mode='economic',pivoting=True);rank=int(np.sum(np.abs(np.diag(r))>max(c.shape)*np.finfo(float).eps*abs(r[0,0])))
 return q[:,:rank]
def residual(x,q):return x-q@(q.T@x)
def cor(x,y):
 x=x-x.mean();y=y-y.mean();den=np.linalg.norm(x)*np.linalg.norm(y)
 return np.clip(x@y/den,-1,1) if den>1e-12 else np.nan
def pcor(x,y,g,rankc):
 n=len(x);rx=rankdata(x);ry=rankdata(y);rg=rankdata(g)
 r=cor(rx,ry);xg=cor(rx,rg);yg=cor(ry,rg);den=np.sqrt((1-xg*xg)*(1-yg*yg));pr=np.clip((r-xg*yg)/den,-1,1) if den>1e-12 else np.nan
 def p(z,df):return 2*tdist.sf(abs(z)*np.sqrt(df/max(1-z*z,1e-15)),df) if df>0 and np.isfinite(z) else np.nan
 # Approximate residual degrees of freedom account for covariate regression.
 return r,p(r,n-rankc-1),pr,p(pr,n-rankc-2)

def run(key,axes,trios,cna,extra,subtypes):
 final=RES/(key+'.branches.tsv')
 if final.exists():print('REUSE',key,flush=True);return
 ex=np.load(CACHE/(key+'.expr.npz'));ge=np.load(CACHE/(key+'.geno.npz'))
 cv=pd.read_csv(CACHE/(key+'.cov.tsv'),sep='\t',index_col=0,keep_default_na=False)
 samples=list(cv.index);gx={x:i for i,x in enumerate(ge['samples'])};exi={donor(x):i for i,x in enumerate(ex['samples'])}
 assert len(exi)==len(ex['samples'])
 X=intnorm(ex['X'][:,[exi[s] for s in samples]]);G=ge['G'][:,[gx[s] for s in samples]]
 genes={x:i for i,x in enumerate(ex['genes'])};snps={x:i for i,x in enumerate(ge['snps'])}
 C=design(cv,continuous_age=(key=='brca'));iscancer=key in TCGA
 if iscancer:ext=extra.reindex(samples);sub=subtypes.reindex(samples)
 elif (CACHE/(key+'.cells.tsv')).exists():ext=pd.read_csv(CACHE/(key+'.cells.tsv'),sep='\t',index_col=0).reindex(samples)
 else:ext=None
 records=[];unavailable=[];binpath=CACHE/(key+'.bn.bin');metapath=CACHE/(key+'.bn.meta.tsv')
 with open(binpath,'wb') as bf:
  for a in axes.itertuples():
   dd=trios[trios.axis_id==a.axis_id]
   reason=None
   if a.L not in genes or a.E not in genes:reason='expression_gene_unavailable'
   elif ext is None:reason='cell_composition_unavailable'
   elif iscancer and (a.L not in cna or a.E not in cna):reason='CNA_gene_unavailable'
   if reason:unavailable.append(dict(axis_id=a.axis_id,key=key,reason=reason));continue
   gs={r.branch:G[snps[r.SNP]] for r in dd.itertuples()};Y=X[[genes[a.L],genes[a.E]]].T
   mask=np.isfinite(Y).all(1)&np.isfinite(C).all(1)&np.isfinite(ext.to_numpy(float)).all(1)
   for g in gs.values():mask &= np.isfinite(g)
   if iscancer:
    cn=np.log2(1+cna.reindex(samples)[[a.L,a.E]].to_numpy(float));mask &=np.isfinite(cn).all(1)
   if mask.sum()<100:unavailable.append(dict(axis_id=a.axis_id,key=key,reason='fewer_than_100_complete_samples'));continue
   subsets=[('Main',mask)]
   if iscancer:
    sm=mask & sub.notna().to_numpy();labs=sub[sm]
    if sm.sum()>=100 and labs.nunique()>=2 and labs.value_counts().min()>=5:subsets.append(('Subtype',sm))
   for comparison,m in subsets:
    q0=basis(C[m]);q1=basis(np.column_stack([C[m],ext.to_numpy(float)[m]]))
    qs={'M0':q0,'M1':q1}
    if iscancer:qs['M2']=basis(np.column_stack([C[m],ext.to_numpy(float)[m],cn[m]]))
    if comparison=='Subtype':qs={'M0s':q0,'M3':basis(np.column_stack([C[m],ext.to_numpy(float)[m],cn[m],pd.get_dummies(sub[m],drop_first=True,dtype=float).to_numpy()]))}
    for model,q in qs.items():
     if m.sum()-q.shape[1]<30:continue
     yy=residual(Y[m],q)
     for branch,g in gs.items():
      gg=g[m];sd=gg.std(ddof=1)
      if sd<1e-12 or np.min(yy.std(0))<1e-12:continue
      gg=(gg-gg.mean())/sd
      rho,p,prho,pp=pcor(yy[:,0],yy[:,1],gg,q.shape[1])
      cis,trans=(yy[:,0],yy[:,1]) if branch=='A' else (yy[:,1],yy[:,0])
      np.concatenate([gg,cis,trans]).astype('<f8').tofile(bf)
      records.append(dict(axis_id=a.axis_id,key=key,branch=branch,model=model,n=int(m.sum()),covariate_rank=q.shape[1],rho=rho,p=p,partial_rho=prho,partial_p=pp,cis_QTL_r=cor(gg,cis)))
 pd.DataFrame(unavailable,columns=['axis_id','key','reason']).to_csv(RES/(key+'.unavailable.tsv'),sep='\t',index=False)
 if not records:print('NO_ASSESSABLE',key,len(unavailable),flush=True);return
 pd.DataFrame(records).to_csv(metapath,sep='\t',index=False)
 p=subprocess.run([str(R),str(ROOT/'code/score_bn.R'),str(R_LIBRARY),str(metapath),str(binpath),str(final)],capture_output=True,text=True)
 (RES/(key+'.R.log')).write_text(p.stdout+'\n'+p.stderr)
 if p.returncode:raise RuntimeError(key+': '+p.stderr)
 df=pd.read_csv(final,sep='\t');ll=df[['posterior_m1','posterior_m2','posterior_m3']].to_numpy();assert np.allclose(ll.sum(1),1)
 print('INFERENCE',key,'axes',len(axes),'assessed',df.axis_id.nunique(),'branch_models',len(df),'unavailable',len(unavailable),flush=True)

if __name__=='__main__':
 axes=pd.read_csv(RES/'original_axes.tsv',sep='\t');trios=pd.read_csv(RES/'original_trios.tsv',sep='\t');cna=pd.read_csv(CACHE/'tcga.cna.tsv.gz',sep='\t',index_col=0);extra=pd.read_csv(CACHE/'tcga.extra.tsv',sep='\t',index_col=0);sub=pd.read_csv(CACHE/'tcga.subtypes.tsv',sep='\t',index_col=0).iloc[:,0]
 for key,a in axes.groupby('key'):run(key,a,trios[trios.key==key],cna,extra,sub)
 print('ALL_INFERENCE_COMPLETE',flush=True)
