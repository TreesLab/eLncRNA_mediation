"""Apply the bundled Excel formatting defaults; no analytical values change."""
from pathlib import Path
import os,sys,runpy,zipfile
from copy import deepcopy
from lxml import etree
ROOT=Path(__file__).resolve().parents[1]
tools=os.environ.get('CONFOUND_SPREADSHEET_TOOLS')
if not tools:raise SystemExit('Set CONFOUND_SPREADSHEET_TOOLS to the bundled spreadsheets/container_tools directory.')
if not hasattr(os,'fchmod'):os.fchmod=lambda fd,mode:None
report_dir = Path(os.environ.get('CONFOUND_REPORT_DIR', ROOT))
book = report_dir / 'deliverables/confound_results_final.xlsx'
sys.argv=[str(Path(tools)/'set_default_font.py'),str(book),'--middle','--print-output','Summary','--print-input','Tissues','--print-input','Axes','--print-input','Branches','--print-input','Tiers','--print-input','COLCA1','--print-support','Methods']
runpy.run_path(sys.argv[0],run_name='__main__')
with zipfile.ZipFile(book) as z:parts={name:z.read(name) for name in z.namelist()}
x=etree.fromstring(parts['xl/styles.xml']);ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
order={'alignment':0,'protection':1,'extLst':2}
for xf in x.xpath('//s:xf',namespaces=ns):
 children=list(xf)
 for c in children:xf.remove(c)
 for c in sorted(children,key=lambda e:order.get(etree.QName(e).localname,0)):xf.append(c)
parts['xl/styles.xml']=etree.tostring(x,encoding='utf-8',xml_declaration=True,standalone=True)
# Keep long tissue names and normalized tissue keys visible in the Axes sheet.
axis=etree.fromstring(parts['xl/worksheets/sheet3.xml'])
cols=axis.find('s:cols',ns)
for c in list(cols):
 start,end=int(c.get('min')),int(c.get('max'))
 if end<2 or start>3:continue
 at=cols.index(c);cols.remove(c)
 for offset,k in enumerate(range(start,end+1)):
  cc=deepcopy(c);cc.set('min',str(k));cc.set('max',str(k))
  if k in [2,3]:cc.set('width','48');cc.set('customWidth','1')
  cols.insert(at+offset,cc)
parts['xl/worksheets/sheet3.xml']=etree.tostring(axis,encoding='utf-8',xml_declaration=True,standalone=True)
with zipfile.ZipFile(book,'w',zipfile.ZIP_DEFLATED) as z:
 for name,b in parts.items():z.writestr(name,b)
print('Final workbook formatting and style element order checked.')
