"""Prepare a typed report from final result files. Does not rerun inference."""
from pathlib import Path
import sys,os,json
ROOT=Path(__file__).resolve().parents[1]
if os.environ.get('CONFOUND_PYTHON_DEPS'):sys.path.insert(0,os.environ['CONFOUND_PYTHON_DEPS'])
import numpy as np,pandas as pd
tables={}
def add(name,df):tables[name]={'columns':list(df.columns),'data':df.astype(object).where(pd.notna(df),None).values.tolist()}
s=pd.read_csv(ROOT/'results/summary.tsv',sep='\t');a=pd.read_csv(ROOT/'results/axis_results.tsv',sep='\t')
add('Tissues',s)
ss=s[s.group.isin(['TCGA','GTEx'])].copy()
e=a[(a.M0!='unassessable')&np.where(a.dataset=='TCGA',a.M2!='unassessable',a.M1!='unassessable')]
b=e[e.M0=='L_to_E'];adjusted=np.where(e.dataset=='TCGA',e.M2,e.M1);k=b[np.where(b.dataset=='TCGA',b.M2,b.M1)=='L_to_E']
ss=pd.concat([ss,pd.DataFrame([dict(group='Combined',model='Final',baseline='M0',original_axes=len(a),assessable_axes=len(e),baseline_L_to_E=len(b),adjusted_L_to_E=int((adjusted=='L_to_E').sum()),retained_L_to_E=len(k),retention_rate=len(k)/len(b))])],ignore_index=True)
add('Summary',ss)
ap=a.drop(columns=['Index']).copy()
for m in ['M0','M1','M2','M0s','M3']:
 na=ap[m].isin(['unassessable','not_applicable']);ap.loc[na,m+'_n']=np.nan
 ap[m+'_evaluable']=np.where(ap[m]=='not_applicable',None,~na)
for m,base in [('M1','M0'),('M2','M0'),('M3','M0s')]:
 ap[m+'_retention_status']=np.select([ap[m]=='not_applicable',(ap[m]=='unassessable')|(ap[base]=='unassessable'),ap[base]!='L_to_E',ap[m]=='L_to_E'],['not_applicable','not_evaluated','baseline_not_reproduced','retained'],default='not_retained')
add('Axes',ap)
add('Branches',pd.read_csv(ROOT/'results/branch_results.tsv.gz',sep='\t'))
add('Tiers',pd.read_csv(ROOT/'results/tier_retention.tsv',sep='\t'))
add('COLCA1',pd.read_csv(ROOT/'results/COLCA1_results.tsv',sep='\t'))
assert len(ap)==6664 and len(tables['Branches']['data'])==19176
(ROOT/'workbook_data.json').write_text(json.dumps(tables,ensure_ascii=False,allow_nan=False),encoding='utf8')
print('Final report inputs prepared without reanalysis.')
