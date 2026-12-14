"""Verify every exported result cell against its typed statistical source."""
from pathlib import Path
import argparse,json,math,posixpath,xml.etree.ElementTree as ET,zipfile

NAMES={'Full_summary':'Full 摘要','Pooled_accuracy':'方向判定合併正確率',
    'Pooled_accuracy_differences':'合併正確率配對差異','Full_statistics':'Full 指標與區間',
    'QTL_power':'QTL 偵測力','QTL_paired_differences':'QTL 配對差異',
    'Full_paired_differences':'Full 配對差異','Background_sensitivity':'背景數目配對差異',
    'Full_replicates':'Full 逐次結果','QTL_replicates':'QTL 逐次結果','Measurement_audit':'量測可靠度檢查'}
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
R='http://schemas.openxmlformats.org/officeDocument/2006/relationships'

def column(n):
    result=''
    while n:
        n,k=divmod(n-1,26);result=chr(65+k)+result
    return result

def main(root):
    root=Path(root)
    if (root/'reproducibility/workbook_data_english.json').exists():
        with zipfile.ZipFile(root/'power_imbalance_results.xlsx') as current:
            first=ET.fromstring(current.read('xl/workbook.xml')).find('s:sheets',NS)[0].attrib['name']
        if first=='Full Summary':
            from validate_english_workbook import validate
            return validate(root)
    source=json.loads((root/'reproducibility/workbook_data.json').read_text(encoding='utf-8'))
    checks=[];numeric=0;strings=0
    with zipfile.ZipFile(root/'power_imbalance_results.xlsx') as z:
        shared=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            shared=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        wb=ET.fromstring(z.read('xl/workbook.xml'))
        rels={x.attrib['Id']:x.attrib['Target'] for x in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
        sheets={x.attrib['name']:rels[x.attrib[f'{{{R}}}id']] for x in wb.find('s:sheets',NS)}
        assert set(sheets)=={NAMES[k] for k in source},'Missing or unexpected result sheets'
        for key,data in source.items():
            target=sheets[NAMES[key]]
            path=target.lstrip('/') if target.startswith('/') else posixpath.normpath(posixpath.join('xl',target))
            tree=ET.fromstring(z.read(path));cells={}
            for c in tree.findall('.//s:sheetData/s:row/s:c',NS):
                assert c.find('s:f',NS) is None,'Unexpected formula in numeric result snapshot'
                kind=c.attrib.get('t','n');v=c.find('s:v',NS)
                if kind=='s':value=shared[int(v.text)]
                elif kind=='inlineStr':value=''.join(c.find('s:is',NS).itertext())
                elif v is None or v.text is None:value=None
                elif kind in ('str','e'):value=v.text
                else:value=float(v.text)
                cells[c.attrib['r']]=value
            matrix=[data['columns']]+data['rows']
            for i,row in enumerate(matrix,5):
                for j,want in enumerate(row,1):
                    address=f'{column(j)}{i}';got=cells.get(address)
                    if want is None:want='n.a.'
                    if isinstance(want,(int,float)):
                        assert isinstance(got,float) and math.isfinite(got),(key,address,'numeric value was not numeric')
                        assert math.isclose(got,want,rel_tol=1e-12,abs_tol=1e-14),(key,address,want,got)
                        numeric+=1
                    else:
                        assert got==want,(key,address,want,got)
                        strings+=1
            checks.append(dict(sheet=NAMES[key],data_rows=len(data['rows']),columns=len(data['columns']),all_cells_match=True))
    result=dict(pass_all=True,sheets=len(checks),numeric_cells_verified=numeric,text_and_na_cells_verified=strings,
        missing_columns=0,all_numeric_source_values_remain_numeric=True,checks=checks)
    (root/'reproducibility/XLSX_VALIDATION.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);a=p.parse_args();main(a.root)
