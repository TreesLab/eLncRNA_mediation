"""Run one stage of the paired measurement-reliability study."""

import argparse
import json
import shutil
import sys
import time
from pathlib import Path

import pandas as pd

from bench.checkpoints import complete, fingerprint
from bench.cli import preflight
from bench.common import sha, tsv
from bench.genotypes import normalize_input
from bench.inference import predict_pairs, run_branches
from bench.power_study import CONDITIONS, collect, configuration
from bench.qtl import discover
from bench.scoring import audit_ld, score
from bench.simulation import generate
from canonical_power_aggregation import aggregate_stage
from run_power_native import archive_pair


OUTPUT = Path("/deliver")
SCRATCH = Path("/power")
PLANS = Path("/plans")
DESIGNS = {"primary": (100, 2000), "background_sensitivity": (10, 5000)}
PAIRED_INPUTS = (
    "genotypes.vcf",
    "expression_sem.tsv",
    "ground_truth.tsv",
    "covariates.tsv",
    "candidates.tsv",
    "background_ground_truth.tsv",
)


def prepare_study(stage):
    destination = OUTPUT / stage
    destination.mkdir(parents=True, exist_ok=True)
    source = PLANS / stage / "STUDY_PLAN.json"
    plan = json.loads(source.read_text())
    repetitions, background = DESIGNS[stage]
    if (
        plan["purpose"] != stage
        or plan["repetitions"] != repetitions
        or plan["conditions"] != {name: list(values) for name, values in CONDITIONS.items()}
        or plan["configuration"] != configuration(1, "equal_reliability", background)
    ):
        raise ValueError(f"Frozen study settings do not match the {stage} workflow")
    target = destination / source.name
    if target.exists() and json.loads(target.read_text()) != plan:
        raise ValueError(f"Study plan changed in {destination}; use a fresh output directory")
    if not preflight(destination / "validation_native"):
        raise RuntimeError("Environment preflight failed")
    shutil.copyfile(source, target)


def simulate_condition(path, config):
    path.mkdir(parents=True, exist_ok=True)
    config["genotypes"]["path"] = str(normalize_input(config["genotypes"], path))
    generate(config, path / "data")


def discover_qtls(path, config):
    if shutil.disk_usage(SCRATCH).free < 10 * 1024**3:
        raise RuntimeError("Less than 10 GiB free; raw results retained for resuming")
    discover(path / "data", path / "qtl_0.05", config, 0.05)


def predict_regulation(path, config):
    data = path / "data"
    qtl = path / "qtl_0.05"
    trios = {branch: qtl / f"{branch}.trios.tsv" for branch in ("A", "B")}
    cis = {
        kind: qtl / f"{kind}.cis.significant.txt"
        for kind in ("lncRNA", "protein_coding")
    }
    branches = run_branches(data, qtl, trios, config)
    destination = qtl / "pct_0.05"
    destination.mkdir(parents=True, exist_ok=True)
    predict_pairs(data, branches, 0.05, destination / "predictions.tsv", cis)


def score_condition(path, config):
    signature = fingerprint(config)
    config["threshold"] = config["thresholds"][0]
    data = path / "data"
    predictions = path / "qtl_0.05" / "pct_0.05"
    table, joined = score(
        pd.read_csv(predictions / "predictions.tsv", sep="\t", float_precision="round_trip"),
        pd.read_csv(data / "ground_truth.tsv", sep="\t", float_precision="round_trip"),
        config,
    )
    tsv(table, predictions / "metrics.tsv")
    tsv(joined, predictions / "predictions_with_truth_FOR_SCORING_ONLY.tsv")
    audit_ld(data, joined, predictions / "causal_lead_ld.tsv")
    complete(path, signature, pd.concat([table], ignore_index=True))


def verify_and_archive(stage, repetition, pair, background, keep):
    owned = (SCRATCH / stage / "runs").resolve()
    if pair.resolve().parent != owned or pair.is_symlink():
        raise ValueError(f"Unsafe scratch cleanup target: {pair}")

    start = time.monotonic()
    latent_hashes = None
    results = []
    for condition in CONDITIONS:
        path = pair / condition
        hashes = {name: sha(path / "data" / name) for name in PAIRED_INPUTS}
        if latent_hashes is None:
            latent_hashes = hashes
        elif hashes != latent_hashes:
            raise RuntimeError(f"Paired latent inputs changed in {stage}/{repetition}/{condition}")
        results.append(collect(path, repetition, condition, background))
    pairing = {
        "repetition": repetition,
        "background_transcripts": background,
        "conditions": list(CONDITIONS),
        "paired_latent_sha256": latent_hashes,
        "all_paired_inputs_identical": True,
        "seconds": time.monotonic() - start,
    }
    (pair / "PAIRING_VERIFIED.json").write_text(json.dumps(pairing, indent=2))
    summaries = tuple(pd.concat(frames, ignore_index=True) for frames in zip(*results))
    archive_pair(OUTPUT / stage, pair, repetition, background, summaries)

    # Snakemake removes its declared temporary files after the archive succeeds.
    keep = set(keep)
    for path in pair.rglob("*"):
        if (
            (path.is_file() or path.is_symlink())
            and path.relative_to(pair).as_posix() not in keep
        ):
            try:
                path.unlink()
            except OSError as error:
                print(f"Could not remove archived working file: {error}", file=sys.stderr)


def summarize_study(stage):
    repetitions, _ = DESIGNS[stage]
    destination = OUTPUT / stage
    aggregate_stage(destination, repetitions)
    completion = {
        "purpose": stage,
        "completed_repetitions": repetitions,
        "conditions": len(CONDITIONS),
        "completed_datasets": repetitions * len(CONDITIONS),
        "verified_archives": repetitions,
    }
    (destination / "RUN_COMPLETED.json").write_text(json.dumps(completion, indent=2))


def main():
    condition_stages = {
        "simulate": simulate_condition,
        "discover-qtls": discover_qtls,
        "predict": predict_regulation,
        "score": score_condition,
    }
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("prepare-study", *condition_stages, "verify-and-archive", "summarize"):
        command = commands.add_parser(name)
        command.add_argument("stage", choices=DESIGNS)
        if name not in ("prepare-study", "summarize"):
            command.add_argument("repetition", type=int)
        if name in condition_stages:
            command.add_argument("condition", choices=CONDITIONS)
        if name == "verify-and-archive":
            command.add_argument("--keep", nargs="+", required=True)
    args = parser.parse_args()

    if args.command == "prepare-study":
        prepare_study(args.stage)
        return
    if args.command == "summarize":
        summarize_study(args.stage)
        return

    repetitions, background = DESIGNS[args.stage]
    if not 1 <= args.repetition <= repetitions:
        parser.error(f"{args.stage} repetition must be in 1–{repetitions}")
    pair = SCRATCH / args.stage / "runs" / f"rep{args.repetition:03d}"
    if args.command == "verify-and-archive":
        verify_and_archive(args.stage, args.repetition, pair, background, args.keep)
        return

    config = configuration(args.repetition, args.condition, background)
    condition_stages[args.command](pair / args.condition, config)


if __name__ == "__main__":
    main()
