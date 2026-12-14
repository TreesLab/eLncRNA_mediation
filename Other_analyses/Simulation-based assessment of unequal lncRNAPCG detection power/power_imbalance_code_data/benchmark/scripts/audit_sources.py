import ast
import argparse
import csv
import hashlib
import json
from pathlib import Path

root=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(); parser.add_argument('--manuscript')
arguments=parser.parse_args()
repo=root/'vendor/eLncRNA_mediation'
inventory=[]
for path in sorted(repo.rglob('*')):
    if path.suffix not in ('.py','.R','.smk','.yaml') or '.git' in path.parts:
        continue
    text=path.read_text(encoding='utf-8')
    imports=[]
    if path.suffix=='.py':
        tree=ast.parse(text)
        imports=sorted({n.module for n in ast.walk(tree) if isinstance(n,ast.ImportFrom) and n.module}|
                       {v.name for n in ast.walk(tree) if isinstance(n,ast.Import) for v in n.names})
    inventory.append(dict(path=str(path.relative_to(repo)).replace('\\','/'),
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),lines=len(text.splitlines()),imports=imports))
manifest=dict(author_repository='https://github.com/TreesLab/eLncRNA_mediation',
    author_commit='507be82477080a2919467260f56500b0f50caf8b',
    qtltools_commit='a9606ee736d8489e3ec54c8b8c92c32fecad3bd0',
    mrpc_version='3.2.0',mrpc_commit='c4968a4c67ced1c291d263244168f954a931c56e',files=inventory,
    bnlearn_version='4.9',bnlearn_tar_sha256=hashlib.sha256((root/'vendor/bnlearn_4.9.tar.gz').read_bytes()).hexdigest(),
    qtltools_fdr_script_sha256=hashlib.sha256((root/'vendor/qtltools_1.3.1/qtltools_runFDR_cis.R').read_bytes()).hexdigest())
if arguments.manuscript:
    manuscript=Path(arguments.manuscript)
    manifest['manuscript']=dict(name=manuscript.name,sha256=hashlib.sha256(manuscript.read_bytes()).hexdigest())
(root/'source_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
rows=[
('Expression normalization','01_prepare_TCGA_data/scripts/TMM_inverse_normalization.R','read counts','TMM and inverse-normal expression','R, edgeR','Simulation starts at continuous SEM expression; raw-count/TMM not reproduced'),
('Covariate residualization','01_prepare_TCGA_data/scripts/adjust_expression.R;02_prepare_GTEx_data/scripts/adjust_expression.R','normalized expression; covariates','covariate-adjusted expression','R, tidyverse','Simulation uses measured-covariate OLS; PEER/clinical factors are not claimed reproduced'),
('Cis discovery','03_eQTLs_prediction/eQTLs_prediction.smk','indexed VCF; adjusted 6-column BED','16-column nominal; 20-column permutation','QTLtools 1.3.1','1 Mb; nominal 1 std-err; permute 1000'),
('Cis FDR','03_eQTLs_prediction/eQTLs_prediction.smk;03_eQTLs_prediction/scripts/filter_nominal_cis_QTLs.py','beta-fitted permutation P; nominal P','transcript nominal thresholds; significant cis variants','R/qvalue; official qtltools_runFDR_cis.R','Storey not BH; threshold alpha .05 or .01'),
('Opposite transcript mapping','03_eQTLs_prediction/eQTLs_prediction.smk','significant cis-SNP VCF; opposite adjusted BED','9-column hits; 100 full permutation hit sets','QTLtools 1.3.1','trans window 1; reporting threshold .05'),
('Trans FDR','03_eQTLs_prediction/scripts/get_FDR_for_trans_nominal_hits.py;03_eQTLs_prediction/scripts/summarize_all_FDRs_of_trans_nominal.py;03_eQTLs_prediction/scripts/get_passed_trans_QTLs.py','sorted nominal and permuted hits','rank-count estimates; Stouffer retained prefix','Python, pandas, numpy, scipy','Adapter preserves algorithm, adds finite EOF/empty handling and configurable alpha'),
('Dual association trios','04_get_trios/scripts/get_trios.py','16-column significant cis; 9-column significant opposite hits','joined SNP/cis/trans trios','Python/pandas','Executed unchanged; A and B independently'),
('Lead SNP selection','04_get_trios/scripts/get_top_variant_trios.py','all trios incl best_hit','best_hit=1 trios','Python/pandas','Executed unchanged; no truth-selected lead'),
('Binary conversion','04_get_trios/scripts/preprocess_vcf_to_binary.R;04_get_trios/scripts/preprocess_bed_to_binary.R','GT VCF; adjusted BED','dosage/expression RDS matrices','R/readr','Executed unchanged from S4 wrapper'),
('BN','04_get_trios/scripts/run_bnlearn.R','trios and 3 aligned matrices','L1..L3; M1..M3; max; best','R/readr/bnlearn','Executed unchanged: standardized G, BGe, equal priors, source tie/NA rules'),
('PCT public source','04_get_trios/scripts/calc_correlation_lncRNA_gene_over_SNP.py','plain GT VCF; normalized BEDs; trios','Spearman rho/P; partial-Spearman rho/P','scipy, pingouin, pandas, pyarrow','Executed unchanged; missing GT=-1 avoided by complete SNP selection'),
('PCT manuscript','supplied manuscript Methods','expression; corresponding SNP','R/ppcor partial-Spearman results','R/ppcor','Separate audit; no unreported substitution'),
('PCT filter','04_get_trios/scripts/summarize_results.py','BN and PCT tables','model if both P<.05 else uncertain','Python/pandas','Adapter parameterizes .05/.01, preserving strict less-than'),
('Branch merge','04_get_trios/scripts/merged_results.py','obsolete 28-column branch tables','merged pair evidence','Python/pandas','Current upstream summarize_results has 12 columns: incompatible; explicit schema adapter'),
('Full consistency','04_get_trios/scripts/summarize_mediation_types.py','two branch models/uncertain states','consistent/single supported model or conflict','Python/pandas','Equivalent pair logic tested against unchanged source'),
('External comparator','vendor/MRPC/R/MRPC.R; scripts/mrpc_adapter.R','same inferred trios, G and adjusted expression','graph edges; directed/undirected/no-edge calls','MRPC 3.2.0; R/graph/pcalg','MRPC-LOND comparator, not full Kvamme tissue-level preprocessing reproduction'),
]
with (root/'SOURCE_MAPPING.tsv').open('w',encoding='utf-8',newline='') as f:
    writer=csv.writer(f,delimiter='\t'); writer.writerow(['step','source','input','output','dependencies','implementation_note']); writer.writerows(rows)
print(f'Audited {len(inventory)} source/configuration files; wrote mapping and hashes.')
