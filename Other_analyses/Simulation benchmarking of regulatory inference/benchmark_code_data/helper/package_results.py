"""Make one compact, checksummed source/reference/results ZIP; exclude raw archives."""
from pathlib import Path
import csv,hashlib,io,json,os,sys,zipfile

def digest(data):return hashlib.sha256(data).hexdigest()
def main():
    project=Path(sys.argv[1]);out=Path(sys.argv[2]);assert json.loads((out/'reproducibility/FINAL_INDEPENDENT_AUDIT.json').read_text())['pass_all']
    assert json.loads((out/'reproducibility/WORKBOOK_VERIFIED.json').read_text())['pass_all']
    files={}
    excluded={'__pycache__','.pytest_cache','.git','node_modules','validation'}
    for folder in ['benchmark','reference','helper']:
        for root,dirs,names in os.walk(project/folder,followlinks=False):
            dirs[:]=[d for d in dirs if d not in excluded and not getattr(Path(root,d),'is_junction',lambda:False)() and not Path(root,d).is_symlink()]
            for name in names:
                p=Path(root,name);relative=p.relative_to(project)
                if not p.is_file() or excluded.intersection(relative.parts):continue
                if folder=='helper' and p.suffix not in {'.py','.ps1','.mjs','.txt'}:continue
                if p.suffix in {'.pyc','.partial','.png'}:continue
                files[str(relative).replace('\\','/')]=p.read_bytes()
    files['README.txt']=(project/'helper/README.txt').read_bytes()
    for name in ['STUDY_PLAN.json','RUN_COMPLETED.json','AGGREGATION_VERIFIED.json','EXECUTION_MODE.json']:
        files[name]=(out/name).read_bytes()
    for p in (out/'results').glob('*.tsv'):files['results/'+p.name]=p.read_bytes()
    for p in (out/'reproducibility').rglob('*'):
        if p.is_file() and p.name not in {'DELIVERABLES_VERIFIED.json','FINAL_DELIVERY.json'}:
            files['reproducibility/'+str(p.relative_to(out/'reproducibility')).replace('\\','/')]=p.read_bytes()
    inventory=[]
    for p in sorted((out/'raw/archive_index').glob('rep*.json')):
        record=json.loads(p.read_text())
        inventory.append(dict(repetition=record['replicate'],archive=record['archive'],
            archive_bytes=record['archive_bytes'],archive_sha256=record['archive_sha256'],
            analytical_signature=record['analytical_signature'],all_members_verified=record['all_members_verified'],
            trans_permutation_runs=record['validation']['trans_permutation_runs']))
    assert len(inventory)==100
    stream=io.StringIO();writer=csv.DictWriter(stream,fieldnames=list(inventory[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader();writer.writerows(inventory)
    files['reproducibility/raw_archive_inventory.tsv']=stream.getvalue().encode()
    assert any(n.startswith('benchmark/example/') for n in files)
    assert not any('.tar.zst' in n for n in files)
    files['MANIFEST.sha256.json']=json.dumps({n:digest(data) for n,data in sorted(files.items())},indent=2).encode()
    target=out/'method_benchmark_code_data.zip';temp=target.with_suffix('.zip.partial')
    with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name,data in sorted(files.items()):z.writestr(name,data)
    with zipfile.ZipFile(temp) as z:
        assert z.testzip() is None and set(z.namelist())==set(files)
        for name,data in files.items():assert digest(z.read(name))==digest(data)
        manifest=json.loads(z.read('MANIFEST.sha256.json'))
        assert all(digest(z.read(n))==h for n,h in manifest.items())
    temp.replace(target)
    result=dict(pass_all=True,zip_members=len(files),zip_bytes=target.stat().st_size,
        zip_sha256=digest(target.read_bytes()),xlsx_sha256=digest((out/'method_benchmark_results.xlsx').read_bytes()),
        all_member_sha256_verified=True,reference_included=True,raw_archives_included=False)
    (out/'reproducibility/DELIVERABLES_VERIFIED.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result))
if __name__=='__main__':main()
