import gzip
import hashlib
import json
import runpy
import subprocess
from pathlib import Path
from types import SimpleNamespace
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
VENDOR = ROOT / 'vendor/eLncRNA_mediation'

class Named(list):
    def __init__(self, value):
        self.named = value if isinstance(value, dict) else {}
        super().__init__(list(value.values()) if isinstance(value, dict) else value)
    def __getattr__(self, name):
        if name in self.named:
            return self.named[name]
        raise AttributeError(name)

def source_python(stage, script, inputs, outputs, log=None, wildcards=None):
    sm = SimpleNamespace(input=Named(inputs), output=Named(outputs),
                         log=[str(log or (str(outputs[0])+'.log'))],
                         wildcards=SimpleNamespace(**(wildcards or {})))
    return runpy.run_path(str(VENDOR / stage / 'scripts' / script),
                          init_globals={'snakemake': sm})

def run(args, log):
    args = [str(v) for v in args]
    log = Path(log); log.parent.mkdir(parents=True, exist_ok=True)
    with log.open('a', encoding='utf-8') as f:
        f.write(json.dumps(args)+'\n'); f.flush()
        subprocess.run(args, stdout=f, stderr=subprocess.STDOUT, check=True)

def open_text(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path, encoding='utf-8')

def read_space(path, width=None):
    with open_text(path) as f:
        rows=[r.split() for r in f if r.strip() and not r.startswith('#')]
    if width is not None and any(len(r)!=width for r in rows):
        raise ValueError(f'{path}: expected {width} columns; wrong QTLtools version?')
    return rows

def tsv(df, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep='\t', index=False, float_format='%.15g', lineterminator='\n')

def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): digest.update(chunk)
    return digest.hexdigest()
