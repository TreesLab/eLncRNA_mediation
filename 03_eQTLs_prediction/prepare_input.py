#!/usr/bin/env python3

import argparse
import ast
import os
import sys
from pathlib import Path


GENE_TYPES = ("lncRNA", "protein_coding")


def parse_args():
    script_dir = Path(__file__).resolve().parent
    repo_root = script_dir.parent

    parser = argparse.ArgumentParser(
        description=(
            "Prepare hard-linked inputs for 03_eQTLs_prediction from "
            "01_prepare_TCGA_data and 02_prepare_GTEx_data."
        )
    )
    parser.add_argument(
        "--config",
        default=script_dir / "config.yaml",
        type=Path,
        help="Path to 03_eQTLs_prediction config.yaml.",
    )
    parser.add_argument(
        "--workdir",
        default=script_dir,
        type=Path,
        help="Destination directory for eQTLs prediction inputs.",
    )
    parser.add_argument(
        "--tcga-dir",
        default=repo_root / "01_prepare_TCGA_data",
        type=Path,
        help="Directory containing TCGA prepared outputs.",
    )
    parser.add_argument(
        "--gtex-dir",
        default=repo_root / "02_prepare_GTEx_data",
        type=Path,
        help="Directory containing GTEx prepared outputs.",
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

    if title:
        print(f"\n{title}", file=file)
    report_rows = rows if max_report == 0 else rows[:max_report]
    for src, dst in report_rows:
        print(f"  {src} -> {dst}", file=file)

    remaining = len(rows) - len(report_rows)
    if remaining > 0:
        print(f"  ... and {remaining} more", file=file)


def source_paths(sample_id, tcga_dir, gtex_dir):
    if sample_id.startswith("TCGA-"):
        vcf = (
            tcga_dir
            / "impute2_results"
            / sample_id
            / f"{sample_id}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.vcf.gz"
        )
        expression_dir = tcga_dir / "expression" / sample_id
    else:
        vcf = (
            gtex_dir
            / "SNPs"
            / sample_id
            / f"GTEx_v8.{sample_id}.filtered.HWE.fix_ref_alt.maf.vcf.gz"
        )
        expression_dir = gtex_dir / "expression" / sample_id

    return vcf, expression_dir


def main():
    args = parse_args()
    sample_list = load_sample_list(args.config)

    required_jobs = []
    optional_jobs = []

    for sample_id in sample_list:
        vcf_src, expression_src_dir = source_paths(sample_id, args.tcga_dir, args.gtex_dir)
        required_jobs.append((vcf_src, args.workdir / "SNPs" / f"{sample_id}.vcf.gz"))

        vcf_tbi_src = Path(f"{vcf_src}.tbi")
        optional_jobs.append((vcf_tbi_src, args.workdir / "SNPs" / f"{sample_id}.vcf.gz.tbi"))

        for gene_type in GENE_TYPES:
            bed_name = f"expression.normalized.adjusted.{gene_type}.sorted.bed.gz"
            required_jobs.append(
                (
                    expression_src_dir / bed_name,
                    args.workdir / "expression" / sample_id / bed_name,
                )
            )
            required_jobs.append(
                (
                    expression_src_dir / f"{bed_name}.tbi",
                    args.workdir / "expression" / sample_id / f"{bed_name}.tbi",
                )
            )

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
        f"missing_optional_vcf_tbi={len(optional_missing)}"
    )

    if optional_missing:
        report_paths(
            "Optional VCF indexes not found; skipped these hard links:",
            optional_missing,
            args.max_report,
        )

    if missing:
        report_paths("Missing required input files:", missing, args.max_report)

    if conflicts:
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
