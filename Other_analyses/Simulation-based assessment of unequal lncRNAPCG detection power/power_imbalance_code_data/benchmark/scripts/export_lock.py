"""Run in the verified Linux container; distinguish pip overlays from conda build paths."""
from importlib import metadata
import json
import subprocess
from pathlib import Path

with open('environment.conda-linux64.lock','w') as f:
    subprocess.run(['micromamba','env','export','-p','/opt/bench-env','--explicit'],stdout=f,check=True)
pip=[]; inventory=[]
for dist in metadata.distributions():
    name=dist.metadata.get('Name'); version=dist.version
    installer=(dist.read_text('INSTALLER') or '').strip()
    if name:
        inventory.append(dict(name=name,version=version,installer=installer))
        if installer=='pip': pip.append(f'{name}=={version}')
Path('environment.pip.lock').write_text('\n'.join(sorted(set(pip),key=str.lower))+'\n')
Path('validation/python_packages.json').write_text(json.dumps(sorted(inventory,key=lambda x:x['name'].lower()),indent=2))
print(f'Exported {len(pip)} pip overlays; remaining packages use explicit conda URLs/hashes.')
