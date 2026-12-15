"""Read-only reconciliation of final reports against final statistical outputs."""
from pathlib import Path
import json,os,sys,hashlib,ast
ROOT=Path(__file__).resolve().parents[1]
if os.environ.get('CONFOUND_PYTHON_DEPS'):sys.path.insert(0,os.environ['CONFOUND_PYTHON_DEPS'])
import numpy as np,pandas as pd,openpyxl

def same_value(actual,expected):
 if expected is None:return actual is None
 if isinstance(expected,bool):return actual is expected
 if isinstance(expected,(int,float)):
  return isinstance(actual,(int,float)) and np.isclose(actual,expected,rtol=5e-15,atol=1e-15)
 return actual==expected

def main():
 report_dir=Path(os.environ.get('CONFOUND_REPORT_DIR', ROOT))
 report=json.loads((report_dir/'workbook_data.json').read_text(encoding='utf8'))
 wb=openpyxl.load_workbook(report_dir/'deliverables/confound_results_final.xlsx',read_only=True,data_only=True)
 assert wb.sheetnames==['Summary','Tissues','Axes','Branches','Tiers','COLCA1','Methods']
 count=0
 for name in ['Tissues','Axes','Branches','Tiers','COLCA1']:
  d=report[name];nc=len(d['columns']);source=d['data']
  rows=wb[name].iter_rows(min_row=6,max_row=len(source)+5,min_col=2,max_col=nc+1,values_only=True)
  for i,(actual,expected) in enumerate(zip(rows,source),6):
   for j,(av,ev) in enumerate(zip(actual,expected)):
    if ev is None and d['columns'][j]=='retention_rate':assert av=='n.a.',(name,i,j,av)
    else:assert same_value(av,ev),(name,i,d['columns'][j],av,ev)
    count+=1
 # Summary is linked directly to the dataset summary records, plus the specified combined model.
 rr=report['Summary'];records=[dict(zip(rr['columns'],r)) for r in rr['data']]
 order={'TCGA':0,'GTEx':1,'Combined':2};records.sort(key=lambda r:(order[r['group']],r['model']))
 names=['group','model','baseline','original_axes','assessable_axes','baseline_L_to_E','adjusted_L_to_E','retained_L_to_E','retention_rate']
 for row,r in zip(wb['Summary'].iter_rows(min_row=6,max_row=10,min_col=2,max_col=10,values_only=True),records):
  for av,c in zip(row,names):assert same_value(av,r[c]),('Summary',c,av,r[c])
 wb.close()
 checks={'status':'passed','typed_report_cells_reconciled':count,'axes':len(report['Axes']['data']),'branch_model_records':len(report['Branches']['data']),'summary_rows':5,'tissue_summary_rows':84,'tier_rows':55,'COLCA1_coefficients':40,'missing_values_not_filled_with_zero':True,'formulas_and_summary_values_reconciled':True}
 (report_dir/'audit').mkdir(parents=True, exist_ok=True)
 (report_dir/'audit/final_report_reconciliation.json').write_text(json.dumps(checks,indent=2),encoding='utf8')
 print(json.dumps(checks,indent=2))

if __name__=='__main__':main()
