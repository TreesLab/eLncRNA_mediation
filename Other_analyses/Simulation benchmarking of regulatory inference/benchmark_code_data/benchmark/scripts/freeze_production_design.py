"""Freeze production parameters before method outcomes are examined."""
import hashlib
import json
from pathlib import Path
import yaml

root=Path(__file__).resolve().parents[1]
c=yaml.safe_load((root/'config.yaml').read_text())
cases=[dict(name='null',scenario='S0')]
for scenario,direction in [('S1','forward'),('S2','reverse')]:
    cases += [dict(name=f'{direction}_b{b}',scenario=scenario,mediation=b) for b in [.3,.6,.9]]
cases += [dict(name=f'horizontal_beta{x}',scenario='S3',direct_E=x) for x in [.2,.5,.8]]
cases += [dict(name=f'LD_r2{x}',scenario='S4',ld_r2=x) for x in [.05,.3,.6,.9]]
cases += [dict(name=f'direct_beta{x}',scenario='S5',direct=x) for x in [0.,.2,.4,.6]]
cases += [dict(name=f'confounding_only_bothG_U{x}',scenario='S6',topology='noncausal',genetic_targets='both',confounding=x) for x in [0.,.25,.5,.75]]
for topology in ['forward','reverse']:
    cases += [dict(name=f'confounded_{topology}_U{x}',scenario='S6',topology=topology,confounding=x) for x in [.25,.5,.75]]
for direction,role in [('L_to_E','L'),('E_to_L','E')]:
    cases += [dict(name=f'power_{direction}_h2{x}',scenario='S7',direction=direction,**{f'h2_{role}':x}) for x in [.05,.25,.5]]
cases += [dict(name='power_forward_E_noise2',scenario='S7',direction='L_to_E',noise_E=2.),
          dict(name='power_reverse_L_noise2',scenario='S7',direction='E_to_L',noise_L=2.)]
c['purpose']='prespecified_production'
c['genotypes']['path']='/work/data/panel/reference.GRCh38.vcf.gz'
c['genotypes']['annotation_path']='/work/data/panel/reference.snps.tsv'
c['simulation'].update(id='production',seed=2026111101,sample_size=350,
    max_snps=2400,pairs_per_case=10,background_transcripts=20000,background_lncRNA_fraction=.25,
    background_causal_fraction=.5,background_h2_range=[.02,.3],genotype_pcs=5,cases=cases)
c['qtl']['fdr_matrix_format']='npy_gz'
c['qtl']['adaptive_fdr_prefix']=True
c['qtl']['trans_workers']=4
c['benchmark'].update(repetitions=100,sample_sizes=[200,350,500],workers=4,candidate_only_inference=True)
text=yaml.safe_dump(c,sort_keys=False)
(root/'config.production.yaml').write_text(text,encoding='utf-8')
profile=json.loads(json.dumps(c)); profile['benchmark'].update(repetitions=1,sample_sizes=[350],workers=1)
profile['thresholds']=[dict(qtl=.05,pct=.05),dict(qtl=.01,pct=.01),dict(qtl=.05,pct=.01),dict(qtl=.01,pct=.05)]
profile['purpose']='production_scale_calibration_and_resource_profile'
(root/'config.production_profile.yaml').write_text(yaml.safe_dump(profile,sort_keys=False),encoding='utf-8')
protocol=dict(config_sha256=hashlib.sha256(text.encode()).hexdigest(),
    populations=['EUR'],assembly='GRCh38',real_individuals=503,windows=24,autosomes=22,
    variants_per_window=100,cases=len(cases),pairs_per_case=10,pairs_per_dataset=10*len(cases),
    background_transcripts=20000,background_lncRNA_fraction=.25,expression_scale='SEM -> INT -> measured covariate residualization',
    primary_sample_sizes=[200,350,500],primary_repetitions_per_size=100,
    thresholds=c['thresholds'],parameters_chosen_before_production_method_results=True,
    source_methods_replaced=False,
    stopping_rule='Fixed repetitions; no early stopping for superiority or favorable significance',
    resource_rule='Measure full-size calibration before scheduling; preserve raw results and do not fill disk',
    calibration_rule='Confirm weak and strong QTL/power regimes; do not choose regimes by method ranking',
    identifiability='S3/S4/S6 can be observationally ambiguous; report accuracy with coverage and abstention',
    missing_original_universe_counts='Awaiting optional author Table S1; 20k background is an explicit design, not claimed identical to original tissues')
(root/'PRODUCTION_PROTOCOL.json').write_text(json.dumps(protocol,indent=2),encoding='utf-8')
print(json.dumps(protocol,indent=2))
