"""Add expanded per-SNP coefficient annotations; require identical simulated measurements."""
import argparse
import json
from pathlib import Path
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from bench.simulation import generate
from bench.common import sha

def refresh(root):
    count=0
    for config in Path(root).rglob('data/config.json'):
        data=config.parent; c=json.loads(config.read_text())
        with tempfile.TemporaryDirectory() as temp:
            target=Path(temp); generate(c,target)
            for original in data.iterdir():
                if original.name=='ground_truth.tsv' or not original.is_file(): continue
                assert sha(original)==sha(target/original.name),f'Measurement changed: {original}'
            data.joinpath('ground_truth.tsv').write_bytes((target/'ground_truth.tsv').read_bytes())
        count+=1
    print(f'Expanded ground-truth metadata for {count} datasets; all measured-input hashes identical.')

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('root'); refresh(p.parse_args().root)
