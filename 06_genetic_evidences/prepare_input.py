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
        description="Prepare hard-linked inputs for 06_genetic_evidences."
    )
    parser.add_argument(
        "--config",
        default=script_dir / "config.yaml",
        type=Path,
        help="Path to 06_genetic_evidences config.yaml.",
    )
    parser.add_argument(
        "--workdir",
        default=script_dir,
        type=Path,
        help="Destination directory for genetic evidences inputs.",
    )
    parser.add_argument(
        "--eqtls-dir",
        default=repo_root / "03_eQTLs_prediction",
        type=Path,
        help="Directory containing 03_eQTLs_prediction outputs and prepared inputs.",
    )
    parser.add_argument(
        "--tcga-dir",
        default=repo_root / "01_prepare_TCGA_data",
        type=Path,
        help="Directory containing 01_prepare_TCGA_data outputs.",
    )
    parser.add_argument(
        "--gtex-dir",
        default=repo_root / "02_prepare_GTEx_data",
        type=Path,
        help="Directory containing 02_prepare_GTEx_data outputs.",
    )
    parser.add_argument(
        "--gwas-dir",
        default=repo_root / "GWAS",
        type=Path,
        help="Directory containing GWAS/{gwas_id}.ma files.",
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
        "sample_list": parse_list(text, "sample_list", config_path),
        "GWAS_list": parse_list(text, "GWAS_list", config_path),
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


def hard_link_first_existing(src_candidates, dst, force=False, dry_run=False):
    for src in src_candidates:
        if Path(src).exists():
            return hard_link(src, dst, force=force, dry_run=dry_run)
    return "missing", Path(src_candidates[0]), Path(dst)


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


def maf_source(sample_id, tcga_dir, gtex_dir):
    if sample_id.startswith("TCGA-"):
        return (
            tcga_dir
            / "impute2_results"
            / sample_id
            / f"{sample_id}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.txt"
        )
    return (
        gtex_dir
        / "SNPs"
        / sample_id
        / f"GTEx_v8.{sample_id}.filtered.HWE.fix_ref_alt.maf.txt"
    )


def add_sample_jobs(sample_id, args, required_jobs, optional_jobs):
    vcf_dst = args.workdir / "SNPs" / sample_id / f"{sample_id}.vcf.gz"
    vcf_sources = [
        args.eqtls_dir / "SNPs" / f"{sample_id}.vcf.gz",
        args.workdir / "SNPs" / sample_id / f"{sample_id}.vcf.gz",
    ]
    required_jobs.append((vcf_sources, vcf_dst))

    vcf_tbi_dst = args.workdir / "SNPs" / sample_id / f"{sample_id}.vcf.gz.tbi"
    optional_jobs.append(
        (
            [Path(f"{src}.tbi") for src in vcf_sources],
            vcf_tbi_dst,
        )
    )

    maf_dst = args.workdir / "SNPs" / sample_id / f"{sample_id}.maf.txt"
    required_jobs.append(([maf_source(sample_id, args.tcga_dir, args.gtex_dir), maf_dst], maf_dst))

    for gene_type in GENE_TYPES:
        bed_path = (
            Path("expression")
            / sample_id
            / f"expression.normalized.adjusted.{gene_type}.sorted.bed.gz"
        )
        bed_dst = args.workdir / bed_path
        bed_sources = [
            args.eqtls_dir / bed_path,
            args.workdir / bed_path,
        ]
        required_jobs.append((bed_sources, bed_dst))
        optional_jobs.append(([Path(f"{src}.tbi") for src in bed_sources], Path(f"{bed_dst}.tbi")))

        cis_qtl_path = (
            Path("eQTLs")
            / sample_id
            / gene_type
            / f"{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt"
        )
        required_jobs.append(
            (
                [args.eqtls_dir / cis_qtl_path, args.workdir / cis_qtl_path],
                args.workdir / cis_qtl_path,
            )
        )


def add_annotation_jobs(args, required_jobs):
    annotation_path = "annotation/gencode.v36.annotation.genes.tsv"
    required_jobs.append(
        (
            [
                args.tcga_dir / annotation_path,
                args.gtex_dir / annotation_path,
                args.workdir / annotation_path,
            ],
            args.workdir / annotation_path,
        )
    )


def add_gwas_jobs(gwas_list, args, required_jobs):
    for gwas_id in gwas_list:
        gwas_path = Path("GWAS") / f"{gwas_id}.ma"
        required_jobs.append(
            (
                [
                    args.gwas_dir / f"{gwas_id}.ma",
                    args.workdir / gwas_path,
                ],
                args.workdir / gwas_path,
            )
        )


def run_jobs(jobs, args):
    statuses = {"linked": 0, "exists": 0, "planned": 0, "missing": 0, "conflict": 0}
    missing = []
    conflicts = []

    for src_candidates, dst in jobs:
        status, src, dst = hard_link_first_existing(
            src_candidates, dst, force=args.force, dry_run=args.dry_run
        )
        statuses[status] += 1
        if status == "missing":
            missing.append((src, dst))
        elif status == "conflict":
            conflicts.append((src, dst))

    return statuses, missing, conflicts


def main():
    args = parse_args()
    config = load_config(args.config)

    required_jobs = []
    optional_jobs = []

    for sample_id in config["sample_list"]:
        add_sample_jobs(sample_id, args, required_jobs, optional_jobs)
    add_annotation_jobs(args, required_jobs)
    add_gwas_jobs(config["GWAS_list"], args, required_jobs)

    required_statuses, missing, conflicts = run_jobs(required_jobs, args)
    optional_statuses, optional_missing, optional_conflicts = run_jobs(optional_jobs, args)

    print(
        "prepare_input summary: "
        f"linked={required_statuses['linked'] + optional_statuses['linked']}, "
        f"already_linked={required_statuses['exists'] + optional_statuses['exists']}, "
        f"planned={required_statuses['planned'] + optional_statuses['planned']}, "
        f"missing_required={len(missing)}, "
        f"missing_optional_indexes={len(optional_missing)}, "
        f"conflicts={len(conflicts) + len(optional_conflicts)}"
    )

    report_paths("Missing required input files:", missing, args.max_report)
    report_paths("Optional indexes not found; skipped these hard links:", optional_missing, args.max_report)
    report_paths(
        "Destination files already exist but are not hard links to the expected source. "
        "Re-run with --force to replace them:",
        conflicts + optional_conflicts,
        args.max_report,
    )

    if missing or conflicts or optional_conflicts:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
