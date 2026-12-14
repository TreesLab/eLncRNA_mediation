"""Extract one verified archive to a new directory without overwriting existing files."""
from pathlib import Path
import argparse,hashlib,json,subprocess,tarfile

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True);p.add_argument('--index',required=True)
    p.add_argument('--out',required=True);a=p.parse_args()
    archive=Path(a.archive);record=json.loads(Path(a.index).read_text());out=Path(a.out).resolve()
    if out.exists() and any(out.iterdir()):raise RuntimeError('Output directory must be new or empty')
    if sha(archive)!=record['archive_sha256']:raise RuntimeError('Archive SHA-256 mismatch')
    out.mkdir(parents=True,exist_ok=True)
    process=subprocess.Popen(['zstd','-d','-q','-c',str(archive)],stdout=subprocess.PIPE)
    restored={}
    with tarfile.open(fileobj=process.stdout,mode='r|') as tar:
        for member in tar:
            target=(out/member.name).resolve()
            if not target.is_relative_to(out):raise RuntimeError('Unsafe archive path')
            if member.isdir():target.mkdir(parents=True,exist_ok=True)
            elif member.isfile():
                target.parent.mkdir(parents=True,exist_ok=True)
                h=hashlib.sha256()
                with tar.extractfile(member) as src,target.open('xb') as dest:
                    for chunk in iter(lambda:src.read(1024*1024),b''):
                        dest.write(chunk);h.update(chunk)
                restored[str(Path(member.name).relative_to(Path(member.name).parts[0]))]=h.hexdigest()
            else:raise RuntimeError('Archive links or special files are not supported')
    process.stdout.close()
    if process.wait()!=0 or restored!=record['files_sha256']:raise RuntimeError('Extracted file verification failed')
    print(json.dumps(dict(extracted=str(out),verified_files=len(restored),pass_all=True)))

if __name__=='__main__':main()
