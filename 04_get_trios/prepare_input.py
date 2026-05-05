#!/usr/bin/env python3

import argparse
import ast
import os
import sys
from pathlib import Path


GENE_TYPES = ("lncRNA", "protein_coding")
TRANS_PAIRS = (
    ("lncRNA", "protein_coding"),
    ("protein_coding", "lncRNA"),
)


def parse_args():
    script_dir = Path(__file__).resolve().parent
    repo_root = script_dir.parent

    parser = argparse.ArgumentParser(
        description=(
            "Prepare hard-linked inputs for 04_get_trios from "
            "03_eQTLs_prediction outputs."
        )
    )
    parser.add_argument(
        "--config",
        default=script_dir / "config.yaml",
        type=Path,
        help="Path to 04_get_trios config.yaml.",
    )
    parser.add_argument(
        "--workdir",
        default=script_dir,
        type=Path,
        help="Destination directory for get_trios inputs.",
    )
    parser.add_argument(
        "--eqtls-dir",
        default=repo_root / "03_eQTLs_prediction",
        type=Path,
        help="Directory containing 03_eQTLs_prediction outputs and inputs.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Replace existing destination files that are not already the same hard link.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print planned links without changing files.",
    )
    parser.add_argument(
        "--max-report",
        default=20,
        type=int,
        help="Maximum number of missing/conflicting paths to print per category. Use 0 for all.",
    )
    return parser.parse_args()


def load_sample_list(config_path):
    text = config_path.read_text()
    start = text.find("sample_list")
    if start < 0:
        raise ValueError(f"Cannot find sample_list in {config_path}")

    open_bracket = text.find("[", start)
    close_bracket = text.find("]", open_bracket)
    if open_bracket < 0 or close_bracket < 0:
        raise ValueError(f"Cannot parse sample_list in {config_path}")

    return ast.literal_eval(text[open_bracket : close_bracket + 1])


def same_file(path_a, path_b):
    try:
        return os.path.samefile(path_a, path_b)
    except FileNotFoundError:
        return False


def hard_link(src, dst, force=False, dry_run=False):
    src = Path(src)
    dst = Path(dst)

    if not src.exists():
        return "missing", src, dst

    if dst.exists():
        if same_file(src, dst):
            return "exists", src, dst
        if not force:
            return "conflict", src, dst
        if not dry_run:
            dst.unlink()

    if dry_run:
        return "planned", src, dst

    dst.parent.mkdir(parents=True, exist_ok=True)
    os.link(src, dst)
    return "linked", src, dst


def report_paths(title, rows, max_report, file=sys.stderr):
    if not rows:
        return

    print(f"\n{title}", file=file)
    report_rows = rows if max_report == 0 else rows[:max_report]
    for src, dst in report_rows:
        print(f"  {src} -> {dst}", file=file)

    remaining = len(rows) - len(report_rows)
    if remaining > 0:
        print(f"  ... and {remaining} more", file=file)


def add_eqtl_jobs(sample_id, eqtls_dir, workdir, required_jobs):
    for gene_type in GENE_TYPES:
        paths = (
            f"eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.vcf",
            (
                f"eQTLs/{sample_id}/{gene_type}/"
                f"{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt"
            ),
        )
        for path in paths:
            required_jobs.append((eqtls_dir / path, workdir / path))

    for cis_type, trans_type in TRANS_PAIRS:
        path = (
            f"eQTLs/{sample_id}/{cis_type}/"
            f"{sample_id}.{trans_type}.trans_QTL_nominal.hits.sorted.passed.txt"
        )
        required_jobs.append((eqtls_dir / path, workdir / path))


def add_expression_jobs(sample_id, eqtls_dir, workdir, required_jobs, optional_jobs):
    for gene_type in GENE_TYPES:
        bed_path = (
            f"expression/{sample_id}/"
            f"expression.normalized.adjusted.{gene_type}.sorted.bed.gz"
        )
        required_jobs.append((eqtls_dir / bed_path, workdir / bed_path))
        optional_jobs.append((eqtls_dir / f"{bed_path}.tbi", workdir / f"{bed_path}.tbi"))


def main():
    args = parse_args()
    sample_list = load_sample_list(args.config)

    required_jobs = []
    optional_jobs = []
    for sample_id in sample_list:
        add_eqtl_jobs(sample_id, args.eqtls_dir, args.workdir, required_jobs)
        add_expression_jobs(sample_id, args.eqtls_dir, args.workdir, required_jobs, optional_jobs)

    statuses = {"linked": 0, "exists": 0, "planned": 0, "missing": 0, "conflict": 0}
    missing = []
    conflicts = []

    for src, dst in required_jobs:
        status, src, dst = hard_link(src, dst, force=args.force, dry_run=args.dry_run)
        statuses[status] += 1
        if status == "missing":
            missing.append((src, dst))
        elif status == "conflict":
            conflicts.append((src, dst))

    optional_missing = []
    for src, dst in optional_jobs:
        status, src, dst = hard_link(src, dst, force=args.force, dry_run=args.dry_run)
        if status == "missing":
            optional_missing.append((src, dst))
        else:
            statuses[status] += 1

    print(
        "prepare_input summary: "
        f"linked={statuses['linked']}, "
        f"already_linked={statuses['exists']}, "
        f"planned={statuses['planned']}, "
        f"missing_required={len(missing)}, "
        f"conflicts={len(conflicts)}, "
        f"missing_optional_bed_tbi={len(optional_missing)}"
    )

    report_paths("Optional BED indexes not found; skipped these hard links:", optional_missing, args.max_report)
    report_paths("Missing required input files:", missing, args.max_report)
    report_paths(
        "Destination files already exist but are not hard links to the expected source. "
        "Re-run with --force to replace them:",
        conflicts,
        args.max_report,
    )

    if missing or conflicts:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
