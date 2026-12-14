"""Check English localization, worksheet guide, and every original numeric cell."""
from pathlib import Path
import argparse,hashlib,json,math,posixpath,re,xml.etree.ElementTree as E,zipfile

HERE=Path(__file__).parent
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
R='http://schemas.openxmlformats.org/officeDocument/2006/relationships'

def column(n):
    result=''
    while n:n,k=divmod(n-1,26);result=chr(65+k)+result
    return result

def read_book(path):
    result={}
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        shared=[''.join(x.itertext()) for x in E.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
        wb=E.fromstring(z.read('xl/workbook.xml'))
        rels={x.attrib['Id']:x.attrib['Target'] for x in E.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
        for sheet in wb.find('s:sheets',NS):
            target=rels[sheet.attrib[f'{{{R}}}id']]
            target=target.lstrip('/') if target.startswith('/') else posixpath.normpath(posixpath.join('xl',target))
            cells={}
            for c in E.fromstring(z.read(target)).findall('.//s:sheetData/s:row/s:c',NS):
                assert c.find('s:f',NS) is None,'Unexpected formula in a frozen-results snapshot'
                kind=c.attrib.get('t','n');v=c.find('s:v',NS)
                if kind=='s':value=shared[int(v.text)]
                elif kind=='inlineStr':value=''.join(c.find('s:is',NS).itertext())
                elif kind in ['str','e']:value=v.text if v is not None else None
                elif v is None:value=None
                else:value=float(v.text)
                cells[c.attrib['r']]=value
            result[sheet.attrib['name']]=cells
    return result

def verify_backup(root,backup):
    source=json.loads((root/'reproducibility/workbook_data.json').read_text(encoding='utf-8'))
    labels=json.loads((HERE/'english_workbook_labels.json').read_text(encoding='utf-8'))
    original=read_book(backup)
    assert len(original)==len(source)==len(labels['names'])==11
    numeric=0
    for (sheet,cells),key in zip(original.items(),labels['names']):
        for i,row in enumerate([source[key]['columns']]+source[key]['rows'],5):
            for j,want in enumerate(row,1):
                got=cells.get(f'{column(j)}{i}')
                if isinstance(want,(int,float)):
                    assert isinstance(got,float) and math.isclose(got,want,rel_tol=1e-12,abs_tol=1e-14),(sheet,i,j,want,got)
                    numeric+=1
                else:assert got==('n.a.' if want is None else want),(sheet,i,j,want,got)
    print(json.dumps(dict(original_workbook_matches_statistical_source=True,numeric_cells=numeric)))
    return original

def validate(root,before=None,workbook=None,record=None):
    root=Path(root);repro=root/'reproducibility'
    raw_bytes=(repro/'workbook_data.json').read_bytes();source=json.loads(raw_bytes)
    labels=json.loads((HERE/'english_workbook_labels.json').read_text(encoding='utf-8'))
    exported=json.loads((repro/'workbook_data_english.json').read_text(encoding='utf-8'))
    assert exported['source_sha256']==hashlib.sha256(raw_bytes).hexdigest()
    target=Path(workbook) if workbook else root/'power_imbalance_results.xlsx'
    actual=read_book(target)
    assert list(actual)==list(labels['names'].values())
    if before:verify_backup(root,Path(before))
    numeric=text=0;checks=[]
    for key,name in labels['names'].items():
        original=source[key];expected=[]
        headings=[]
        for h in original['columns']:
            translated=labels['headers'][h]
            if h=='estimate' and key=='Pooled_accuracy':translated='Pooled directional accuracy'
            if h=='estimate' and key=='Pooled_accuracy_differences':translated='Change in pooled directional accuracy'
            if h=='mean' and key in ['Full_paired_differences','QTL_paired_differences','Background_sensitivity']:translated='Mean paired change'
            headings.append(translated)
        expected.append(headings)
        for row in original['rows']:
            translated=[]
            for col,v in zip(original['columns'],row):
                if v is None:v='NA'
                elif isinstance(v,str):v=labels['headers'][v] if col=='metric' else labels['values'].get(v,v)
                translated.append(v)
            expected.append(translated)
        assert exported['sheets'][key]['columns']==headings
        assert exported['sheets'][key]['rows']==expected[1:]
        cells=actual[name]
        for i,row in enumerate(expected,5):
            for j,want in enumerate(row,1):
                address=f'{column(j)}{i}';got=cells.get(address)
                if isinstance(want,(int,float)):
                    assert isinstance(got,float) and math.isfinite(got) and math.isclose(got,want,rel_tol=1e-12,abs_tol=1e-14),(name,address,want,got)
                    numeric+=1
                else:assert got==want,(name,address,want,got);text+=1
        assert cells['A2']==name and cells['A3']==labels['notes'][key]
        assert not re.search(r'[\u3400-\u9fff]',name)
        assert not any(re.search(r'[\u3400-\u9fff]',v) for v in cells.values() if isinstance(v,str))
        checks.append(dict(sheet=name,data_rows=len(original['rows']),columns=len(original['columns']),all_cells_match=True))
    guide=actual['Full Summary'];assert guide['A16']=='Worksheet guide'
    assert guide['A18']=='Worksheet' and guide['C18']=='Contents and interpretation'
    for row,(key,name) in enumerate(labels['names'].items(),19):
        assert guide[f'A{row}']==name and guide[f'C{row}']==labels['guide'][key]
    result=dict(pass_all=True,sheets=11,numeric_cells_verified=numeric,text_and_na_cells_verified=text,
        original_numeric_values_unchanged=True,original_data_row_counts_unchanged=True,missing_columns=0,
        all_numeric_source_values_remain_numeric=True,english_only_visible_text=True,worksheet_guide_entries_verified=11,
        checked_workbook=str(target),checks=checks)
    output=Path(record) if record else repro/'XLSX_VALIDATION.json'
    output.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result))
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--before');p.add_argument('--workbook');p.add_argument('--record');p.add_argument('--preflight',action='store_true');a=p.parse_args()
    if a.preflight:verify_backup(Path(a.root),Path(a.before))
    else:validate(a.root,a.before,a.workbook,a.record)
