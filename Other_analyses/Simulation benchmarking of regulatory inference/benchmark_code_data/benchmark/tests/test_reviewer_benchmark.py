import copy,json
import numpy as np
import pandas as pd
from bench.simulation import generate
from bench.reviewer_benchmark import prepare_predictions,count_outcomes,add_rates,CASES

def test_reverse_pleiotropy_has_correct_causal_and_direct_paths(real_data,tmp_path):
    c,_,_=real_data;c=copy.deepcopy(c)
    c['simulation'].update(background_transcripts=0,causal_snps=1,
        cases=[dict(name='p_f',scenario='S5',direct=.3),dict(name='p_r',scenario='S5',direction='E_to_L',direct=.3)])
    truth=generate(c,tmp_path).set_index('case')
    a=truth.loc['p_f'];b=truth.loc['p_r']
    assert a.truth_direction=='L_to_E' and b.truth_direction=='E_to_L'
    assert a.mediation_L_to_E==b.mediation_E_to_L==c['simulation']['mediation']
    assert a.mediation_E_to_L==b.mediation_L_to_E==0
    assert a.direct_E==b.direct_L==.3
    assert a.direct_L==np.sqrt(c['simulation']['h2_L'])
    assert b.direct_E==np.sqrt(c['simulation']['h2_E'])
    assert json.loads(b.direct_snp_effects_L)[0]['beta_standardized_dosage']==.3

def test_association_baseline_does_not_require_qtl_eligibility():
    raw=pd.DataFrame(dict(eLncRNA=['L1','L2'],eGene=['E1','E2'],method=['Association']*2,
        association_q=[.001,.2],eligible=[False,False],prediction=['unassigned']*2))
    p=prepare_predictions(raw)
    assert list(p.prediction)==['associated','unassigned']
    assert p.eligible.all() and list(raw.prediction)==['unassigned','unassigned']

def test_false_discoveries_direction_and_zero_call_definitions():
    p=pd.DataFrame(dict(method=['Full']*4,truth_direction=['L_to_E','E_to_L','none','none'],
        prediction=['L_to_E','L_to_E','E_to_L','unassigned'],case=['test']*4))
    r=add_rates(count_outcomes(p),'Full')
    assert r['n_correct_direction']==r['n_wrong_direction']==r['n_noncausal_calls']==1
    assert np.isclose(r['edge_fdp'],1/3) and np.isclose(r['directional_fdp'],2/3)
    assert r['orientation_accuracy']==r['correct_direction_sensitivity']==.5
    assert np.isclose(r['directional_precision'],1/3)
    p['prediction']='unassigned';r=add_rates(count_outcomes(p),'Full')
    assert r['edge_fdp']==r['directional_fdp']==0 and np.isnan(r['orientation_accuracy'])
    p['method']='Association';p['prediction']=['associated','associated','associated','unassigned']
    r=add_rates(count_outcomes(p),'Association')
    assert np.isclose(r['edge_fdp'],1/3) and np.isnan(r['directional_fdp']) and np.isnan(r['orientation_accuracy'])

def test_design_covers_both_directions_and_nonmediation_in_each_stress():
    from collections import Counter
    counts=Counter(c['group'] for c in CASES)
    assert counts=={'Independent null':1,'Low LD':3,'High LD':3,'Pleiotropy':3,'Confounding':3}
