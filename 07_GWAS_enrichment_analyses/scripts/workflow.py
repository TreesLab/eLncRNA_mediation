"""Share configuration and input lookups between the Snakefile and rule scripts."""

from pathlib import Path
import shutil
import sys

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))

import batch_nominal_all_enrichment as analysis

CHROMOSOMES = range(1, 23)
LD_EXTENSIONS = (".l2.ldscore.gz", ".l2.M", ".l2.M_5_50")
KIND_INDEX = {kind: index for index, (_, kind) in enumerate(analysis.KINDS)}


def workflow_options(config):
    selection = config["selection"]
    annotation = config["annotation"]
    tools = config["tools"]
    audit = config["audit"]
    base = [
        "--root", ".",
        "--output", "results",
        "--unmapped-reference", annotation["unmapped_reference"],
        "--fgwas-k", str(tools["fgwas_k"]),
    ]
    if selection["dataset"]:
        base.extend(["--dataset", selection["dataset"]])
    for key in ("tissue", "gwas"):
        if selection[key]:
            base.extend(["--" + key, *selection[key]])
    for key, value in config["paths"].items():
        if value is not None and key != "reference_cache":
            base.extend(["--" + key.replace("_", "-"), str(value)])
    mode = annotation["mode"]
    if mode == "nominal_p" and annotation["nominal_p"] is not None:
        base.extend(["--nominal-p", str(annotation["nominal_p"])])
    elif mode in {"pass_threshold", "nominal_all"} and annotation["nominal_p"] is None:
        base.append("--" + mode.replace("_", "-"))
    else:
        raise ValueError("Set annotation.nominal_p only when annotation.mode is nominal_p")
    if not selection["models"] or len(set(selection["models"])) != len(selection["models"]):
        raise ValueError("selection.models must contain at least one model and no duplicates")
    fgwas = ["--fgwas", str(tools["fgwas"])]
    if tools["keep_fgwas_inputs"]:
        fgwas.append("--keep-fgwas-inputs")
    cache = config["paths"]["reference_cache"]
    return {
        "base": base,
        "models": ["--models", *selection["models"]],
        "mapping": ["--reference-cache", str(cache)] if cache else [],
        "ldsc": ["--ldsc-python", str(tools["ldsc_python"])],
        "fgwas": fgwas,
        "audit": ["--table-s2", str(audit["table_s2"])]
        + (["--skip-table-s2-audit"] if audit["skip_table_s2"] else []),
    }


def executable(command, flag):
    path = shutil.which(command)
    if path is None:
        raise ValueError(f"Executable for {flag} was not found: {command}")
    return str(Path(path).absolute())


def rule_args(job, stage="all"):
    _, args = analysis.parse_args([
        "--stage", stage, "--threads", str(job.threads), *job.params.cli,
    ])
    return args


def finish_fit(args, status, completion, tool):
    if status == "failed":
        raise RuntimeError(f"{tool} fit failed. See console.log in the model directory.")
    analysis.common.write_json(Path(completion), {"models": list(analysis.selected_models(args))})


def qtl_sources(args, dataset, tissue):
    source = {
        "nominal.pass_threshold": analysis.pass_threshold_source,
        "nominal_p": analysis.nominal_source,
        "nominal_all": analysis.bed_source,
    }[analysis.annotation_mode(args)]
    return [source(args, dataset, tissue, index) for index in KIND_INDEX.values()]


def audit_inputs(args):
    sources = [path for path in analysis.audit_sources(args) if path.is_file()]
    if not args.skip_table_s2_audit:
        sources.append(args.table_s2)
        for folder in ("output_fgwas", "output_fgwas_ma"):
            sources.extend(sorted((args.root / "runs_fgwas" / folder).glob("*.params")))
        folder = args.ldsc_root / "runs_R/results_baseline_v1.2_nominal_all"
        sources.extend(sorted(folder.glob("*_partitioned.results")))
    return sources
