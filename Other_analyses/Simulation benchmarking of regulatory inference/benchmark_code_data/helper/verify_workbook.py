"""Verify every delivered table cell, numeric type and XLSX container integrity."""
from pathlib import Path
import json,math,re,sys,zipfile
from xml.etree import ElementTree as ET

NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
    'r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
def main():
    out=Path(sys.argv[1]);expected=Path(sys.argv[2]);target=out/'method_benchmark_results.xlsx'
    payload=json.loads((out/'results/workbook_payload.json').read_text())
    blocks=json.loads((expected/'expected_cells.json').read_text())
    checked=0;numeric=0
    with zipfile.ZipFile(target) as z:
        assert z.testzip() is None
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            root=ET.fromstring(z.read('xl/sharedStrings.xml'))
            strings=[''.join(si.itertext()) for si in root.findall('s:si',NS)]
        workbook=ET.fromstring(z.read('xl/workbook.xml'))
        rels=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        mapping={r.attrib['Id']:r.attrib['Target'] for r in rels}
        sheets={};names=[]
        for s in workbook.findall('s:sheets/s:sheet',NS):
            name=s.attrib['name'];names.append(name);rel=mapping[s.attrib['{'+NS['r']+'}id']]
            file=rel.lstrip('/') if rel.startswith('/') else 'xl/'+rel
            root=ET.fromstring(z.read(file));cells={}
            for c in root.findall('.//s:sheetData/s:row/s:c',NS):
                typ=c.attrib.get('t','n');v=c.find('s:v',NS)
                if typ=='s':value=strings[int(v.text)]
                elif typ=='inlineStr':value=''.join(c.find('s:is',NS).itertext())
                elif v is not None:value=float(v.text) if typ=='n' else v.text
                else:value=None
                assert typ!='e',(name,c.attrib['r'],value)
                if isinstance(value,str):assert not re.search(r'[\u3400-\u9fff]',value),(name,value)
                cells[c.attrib['r']]=(value,typ)
            sheets[name]=cells
        assert names==[s['name'] for s in payload['sheets']]
        for spec in payload['sheets']:
            assert sheets[spec['name']]['A2'][0]==spec['title']
            assert sheets[spec['name']]['A4'][0]==spec['subtitle']
            if spec.get('note'):assert sheets[spec['name']]['A5'][0]==spec['note']
        for block in blocks:
            first=block['range'].split(':')[0]
            start=int(re.search(r'\d+',first).group())
            for rowindex,row in enumerate(block['values'],start):
                for colindex,value in enumerate(row,1):
                    label='';c=colindex
                    while c: c,r=divmod(c-1,26);label=chr(65+r)+label
                    address=f'{label}{rowindex}';actual,typ=sheets[block['sheet']].get(address,(None,None))
                    if isinstance(value,(float,int)) and not isinstance(value,bool):
                        assert typ=='n' and isinstance(actual,float),(block['sheet'],address,typ)
                        assert math.isclose(actual,value,rel_tol=1e-12,abs_tol=1e-12),(block['sheet'],address,value,actual)
                        numeric+=1
                    else:assert actual==value,(block['sheet'],address,value,actual)
                    checked+=1
    result=dict(pass_all=True,worksheets=names,checked_table_cells=checked,
        numeric_cells_verified=numeric,all_numeric_types_retained=True,
        zip_crc_verified=True,excel_error_cells=0,english_only=True)
    (out/'reproducibility/WORKBOOK_VERIFIED.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result))
if __name__=='__main__':main()
