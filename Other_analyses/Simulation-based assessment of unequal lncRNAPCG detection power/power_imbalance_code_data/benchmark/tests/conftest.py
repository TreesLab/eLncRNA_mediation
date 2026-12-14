import copy
import pytest
from bench.cli import load
from bench.common import ROOT
from bench.simulation import generate

@pytest.fixture(scope='session')
def real_data(tmp_path_factory):
    c=load(ROOT/'config.yaml')
    c['genotypes']['path']=str(ROOT/'example/real_chr22.vcf')
    c['simulation'].update(sample_size=120,pairs_per_case=1,background_transcripts=120,max_snps=600)
    out=tmp_path_factory.mktemp('real_simulation')
    truth=generate(c,out)
    return c,out,truth
