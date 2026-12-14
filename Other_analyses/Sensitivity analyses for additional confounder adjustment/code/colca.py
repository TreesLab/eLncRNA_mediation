import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'python_deps'))
import numpy as np,pandas as pd
from scipy.stats import t as tdist
from infer import CACHE,RES,donor,design,basis,residual,intnorm
def bh(p):
 p=np.asarray(p);ix=np.argsort(p);q=np.empty_like(p);q[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q
def main():
 a=pd.read_csv(RES/'original_axes.tsv',sep='\t');tr=pd.read_csv(RES/'original_trios.tsv',sep='\t');tiers=pd.read_csv(RES/'original_tiers.tsv',sep='\t');key='colontransverse'
 targets=set(tiers[(tiers.L=='ENSG00000196167.10')&(tiers.direction_tier=='T2-1')].E)
 aa=a[(a.key==key)&a.E.isin(targets)&(a.L_symbol=='COLCA1')];assert len(aa)==8
 ex=np.load(CACHE/(key+'.expr.npz'));ge=np.load(CACHE/(key+'.geno.npz'));cv=pd.read_csv(CACHE/(key+'.cov.tsv'),sep='\t',index_col=0)
 cells=pd.read_csv(CACHE/(key+'.cells.tsv'),sep='\t',index_col=0);samples=list(cv.index);ei={donor(x):i for i,x in enumerate(ex['samples'])};gi={s:i for i,s in enumerate(ge['samples'])};genes={g:i for i,g in enumerate(ex['genes'])};snps={g:i for i,g in enumerate(ge['snps'])}
 X=intnorm(ex['X'][:,[ei[s] for s in samples]]);G=ge['G'][:,[gi[s] for s in samples]]
 mediators={'COLCA1':'ENSG00000196167','POU2AF2':'ENSG00000150750','POU2AF3':'ENSG00000214290'}
 mid={label:next(g for g in genes if g.split('.')[0]==stable) for label,stable in mediators.items()}
 C=design(cv);Z=cells.reindex(samples).to_numpy(float)
 records=[];diag=[]
 for ax in aa.itertuples():
  snp=tr[(tr.axis_id==ax.axis_id)&(tr.branch=='A')].SNP.iloc[0];gg=G[snps[snp]]
  Y=X[genes[ax.E]];MM=np.column_stack([X[genes[mid[k]]] for k in mid]);m=np.isfinite(Z).all(1)&np.isfinite(gg)&np.isfinite(MM).all(1)&np.isfinite(Y)
  y=Y[m];y=(y-y.mean())/y.std(ddof=1);mm=MM[m];mm=(mm-mm.mean(0))/mm.std(0,ddof=1)
  cc=np.column_stack([C[m],gg[m]]);n=len(y)
  for model,controls,predictors in [('Original_covariates_and_SNP',cc,[0]),('Plus_cell_composition',np.column_stack([cc,Z[m]]),[0]),('Joint_competing_mediators',np.column_stack([cc,Z[m]]),[0,1,2])]:
   q=basis(controls);ry=residual(y,q);rx=residual(mm[:,predictors],q);rank=q.shape[1]+np.linalg.matrix_rank(rx);df=n-rank
   gram=rx.T@rx;inv=np.linalg.inv(gram);beta=inv@rx.T@ry;err=ry-rx@beta;h=np.sum(q*q,1)+np.sum((rx@inv)*rx,1)
   cov=inv@(rx.T@((err/(1-h))[:,None]**2*rx))@inv;se=np.sqrt(np.diag(cov));ps=2*tdist.sf(np.abs(beta/se),df);crit=tdist.ppf(.975,df)
   for j,idx in enumerate(predictors):records.append(dict(axis_id=ax.axis_id,tissue=ax.tissue,eGene=ax.E,eGene_symbol=ax.E_symbol,SNP=snp,model=model,predictor=list(mid)[idx],n=n,beta=beta[j],CI_lower=beta[j]-crit*se[j],CI_upper=beta[j]+crit*se[j],P=ps[j],residual_df=df))
   if model=='Joint_competing_mediators':
    corr=np.corrcoef(residual(mm,q).T);diag.append(dict(axis_id=ax.axis_id,eGene_symbol=ax.E_symbol,n=n,residual_predictor_condition_number=np.linalg.cond(rx),COLCA1_POU2AF2_partial_r=corr[0,1],COLCA1_POU2AF3_partial_r=corr[0,2],POU2AF2_POU2AF3_partial_r=corr[1,2]))
 df=pd.DataFrame(records);df['BH_q']=np.nan
 for model,idx in df.groupby('model').groups.items():df.loc[idx,'BH_q']=bh(df.loc[idx,'P'])
 df.to_csv(RES/'COLCA1_results.tsv',sep='\t',index=False);pd.DataFrame(diag).to_csv(RES/'COLCA1_diagnostics.tsv',sep='\t',index=False)
 print(df[['eGene_symbol','model','predictor','n','beta','P','BH_q']].to_string(index=False),flush=True)
if __name__=='__main__':main()
