#!/usr/bin/env python3

import argparse
import ast
import os
import re
import sys
from pathlib import Path


def parse_args():
    script_dir = Path(__file__).resolve().parent
    repo_root = script_dir.parent

    parser = argparse.ArgumentParser(
        description=(
            "Prepare hard-linked inputs for 05_clinical_evidences from "
            "01_prepare_TCGA_data outputs."
        )
    )
    parser.add_argument(
        "--config",
        default=script_dir / "config.yaml",
        type=Path,
        help="Path to 05_clinical_evidences config.yaml.",
    )
    parser.add_argument(
        "--workdir",
        default=script_dir,
        type=Path,
        help="Destination directory for clinical evidences inputs.",
    )
    parser.add_argument(
        "--tcga-dir",
        default=repo_root / "01_prepare_TCGA_data",
        type=Path,
        help="Directory containing 01_prepare_TCGA_data outputs.",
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


def load_config(config_path):
    text = config_path.read_text()
    return {
        "TCGA_list": parse_list(text, "TCGA_list", config_path),
        "TCGA_star_gene_count_file_list": parse_scalar(
            text, "TCGA_star_gene_count_file_list", config_path
        ),
        "TCGA_clinical_data": parse_scalar(text, "TCGA_clinical_data", config_path),
    }


def parse_list(text, key, config_path):
    start = text.find(key)
    if start < 0:
        raise ValueError(f"Cannot find {key} in {config_path}")

    open_bracket = text.find("[", start)
    close_bracket = text.find("]", open_bracket)
    if open_bracket < 0 or close_bracket < 0:
        raise ValueError(f"Cannot parse {key} in {config_path}")

    return ast.literal_eval(text[open_bracket : close_bracket + 1])


def parse_scalar(text, key, config_path):
    match = re.search(rf"^{re.escape(key)}:\s*['\"]?([^'\"\n]+)['\"]?\s*$", text, re.MULTILINE)
    if not match:
        raise ValueError(f"Cannot parse {key} in {config_path}")
    return match.group(1)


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


def add_expression_jobs(cancer_type, tcga_dir, workdir, required_jobs):
    paths = (
        f"expression/{cancer_type}/expression.read_count.filtered.normalized.txt",
        f"expression/{cancer_type}/{cancer_type}.clinical_data.txt",
    )
    for path in paths:
        required_jobs.append((tcga_dir / path, workdir / path))


def main():
    args = parse_args()
    config = load_config(args.config)

    required_jobs = []
    for cancer_type in config["TCGA_list"]:
        add_expression_jobs(cancer_type, args.tcga_dir, args.workdir, required_jobs)

    required_local = [
        args.workdir / config["TCGA_star_gene_count_file_list"],
        args.workdir / config["TCGA_clinical_data"],
    ]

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

    missing_local = [(path, path) for path in required_local if not path.exists()]

    print(
        "prepare_input summary: "
        f"linked={statuses['linked']}, "
        f"already_linked={statuses['exists']}, "
        f"planned={statuses['planned']}, "
        f"missing_required={len(missing)}, "
        f"missing_local_refs={len(missing_local)}, "
        f"conflicts={len(conflicts)}"
    )

    report_paths("Missing required input files:", missing, args.max_report)
    report_paths("Missing local refs required by config.yaml:", missing_local, args.max_report)
    report_paths(
        "Destination files already exist but are not hard links to the expected source. "
        "Re-run with --force to replace them:",
        conflicts,
        args.max_report,
    )

    if missing or missing_local or conflicts:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
