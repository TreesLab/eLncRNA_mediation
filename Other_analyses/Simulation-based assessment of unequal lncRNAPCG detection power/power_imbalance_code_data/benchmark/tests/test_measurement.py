import copy
import numpy as np
import pandas as pd
import pytest
from bench.measurement import observe
from bench.simulation import generate
from bench.common import sha

def test_observation_error_reliability_and_common_draws():
    x=np.random.default_rng(16).normal(size=(4,10000))
    y1,a1=observe(x,['lncRNA']*2+['protein_coding']*2,dict(lncRNA=.9,protein_coding=.9),123)
    y2,a2=observe(x,['lncRNA']*2+['protein_coding']*2,dict(lncRNA=.5,protein_coding=.9),123)
    assert np.allclose(y2[:2]-x[:2],3*(y1[:2]-x[:2]))
    assert np.array_equal(y1[2:],y2[2:])
    assert np.max(abs(a2.realized_variance_component_reliability-a2.target_reliability))<.015
    perfect,_=observe(x,['lncRNA']*4,dict(lncRNA=1.),123)
    assert np.array_equal(perfect,x)
    with pytest.raises(ValueError): observe(x,['lncRNA']*4,dict(lncRNA=0),123)

def test_measurement_never_changes_latent_biology_or_genotypes(real_data,tmp_path):
    c,baseline,truth=real_data
    hashes={name:sha(baseline/name) for name in ['expression_sem.tsv','ground_truth.tsv',
        'genotypes.vcf','covariates.tsv','candidates.tsv']}
    c=copy.deepcopy(c); c['measurement']=dict(reliability=dict(lncRNA=.5,protein_coding=.9))
    generate(c,tmp_path)
    assert all(sha(tmp_path/name)==value for name,value in hashes.items())
    assert sha(tmp_path/'expression_normalized.tsv')!=sha(baseline/'expression_normalized.tsv')
    audit=pd.read_csv(tmp_path/'measurement_audit.tsv',sep='\t')
    assert set(audit.target_reliability)=={.5,.9}
    assert len(audit)==len(pd.read_csv(tmp_path/'expression_sem.tsv',sep='\t'))
