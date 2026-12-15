"""Run individual stages of the frozen five-method benchmark."""

import argparse
import shutil
import sys
import time

import pandas as pd

from bench.checkpoints import complete, fingerprint
from bench.common import tsv
from bench.genotypes import normalize_input
from bench.inference import predict_pairs, run_branches
from bench.qtl import discover
from bench.reviewer_benchmark import REPETITIONS, configuration
from bench.scoring import audit_ld, score
from bench.simulation import generate
from run_native import SCRATCH, archive_dataset, finish_study, prepare_study


def simulate_dataset(repetition, path):
    config = configuration(repetition)
    path.mkdir(parents=True, exist_ok=True)
    config["genotypes"]["path"] = str(normalize_input(config["genotypes"], path))
    generate(config, path / "data")


def discover_qtls(repetition, path):
    if shutil.disk_usage(SCRATCH).free < 12 * 1024**3:
        raise RuntimeError("Scratch has less than 12 GiB free; partial results retained")
    discover(path / "data", path / "qtl_0.05", configuration(repetition), 0.05)


def predict_regulation(repetition, path):
    data = path / "data"
    qtl = path / "qtl_0.05"
    trios = {branch: qtl / f"{branch}.trios.tsv" for branch in ("A", "B")}
    cis = {
        kind: qtl / f"{kind}.cis.significant.txt"
        for kind in ("lncRNA", "protein_coding")
    }
    branches = run_branches(data, qtl, trios, configuration(repetition))
    predictions = qtl / "pct_0.05" / "predictions.tsv"
    predictions.parent.mkdir(parents=True, exist_ok=True)
    predict_pairs(data, branches, 0.05, predictions, cis)


def score_and_archive(repetition, path, keep):
    owned = (SCRATCH / "runs").resolve()
    if path.resolve().parent != owned or path.is_symlink():
        raise RuntimeError(f"Unsafe scratch cleanup target: {path}")
    start = time.time()
    config = configuration(repetition)
    config["threshold"] = config["thresholds"][0]
    data = path / "data"
    predictions = path / "qtl_0.05" / "pct_0.05"
    # Keep the generic runner's scoring records inside the archive.
    table, joined = score(
        pd.read_csv(predictions / "predictions.tsv", sep="\t", float_precision="round_trip"),
        pd.read_csv(data / "ground_truth.tsv", sep="\t", float_precision="round_trip"),
        config,
    )
    tsv(table, predictions / "metrics.tsv")
    tsv(joined, predictions / "predictions_with_truth_FOR_SCORING_ONLY.tsv")
    audit_ld(data, joined, predictions / "causal_lead_ld.tsv")
    signature = fingerprint(configuration(repetition))
    complete(path, signature, pd.concat([table], ignore_index=True))
    archive_dataset(path, repetition, signature, start)

    # Snakemake manages the declared temporary files. Release the other
    # working files only after the verified archive and its index exist.
    keep = set(keep)
    for artifact in path.rglob("*"):
        if (artifact.is_file() or artifact.is_symlink()) and (
            artifact.relative_to(path).as_posix() not in keep
        ):
            try:
                artifact.unlink()
            except OSError as error:
                print(f"Could not remove archived working file: {error}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("prepare-study")
    commands.add_parser("summarize")
    for name in ("simulate", "discover-qtls", "predict", "score-and-archive"):
        command = commands.add_parser(name)
        command.add_argument("repetition", type=int, choices=range(1, REPETITIONS + 1))
        if name == "score-and-archive":
            command.add_argument("--keep", nargs="+", required=True)
    args = parser.parse_args()

    if args.command == "prepare-study":
        prepare_study()
        return
    if args.command == "summarize":
        finish_study()
        return

    path = SCRATCH / "runs" / f"rep{args.repetition:03d}"
    if args.command == "score-and-archive":
        score_and_archive(args.repetition, path, args.keep)
        return
    stage = {
        "simulate": simulate_dataset,
        "discover-qtls": discover_qtls,
        "predict": predict_regulation,
    }[args.command]
    stage(args.repetition, path)


if __name__ == "__main__":
    main()
