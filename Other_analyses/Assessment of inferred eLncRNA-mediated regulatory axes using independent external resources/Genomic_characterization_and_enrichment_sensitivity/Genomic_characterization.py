"""Annotate Table S3 pairs and axes using GENCODE gene and exon features."""

import argparse
from collections import defaultdict
import gzip
from pathlib import Path

import openpyxl
import pandas as pd


PAIR_COLUMNS = [
    "lnc", "lnc_symbol", "gene", "gene_symbol", "inferred", "both",
    "LncRNA2Target", "LncTarD", "Union", "ENCORI1", "ENCORI2",
]
ANNOTATION_COLUMNS = [
    "mapped", "same_chr", "distance", "same_strand",
    "body_overlap", "exon_overlap", "divergent",
]


def read_annotation(gtf, gene_ids):
    genes = {}
    exons = defaultdict(list)
    with gzip.open(gtf, "rt") as source:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            feature = fields[2]
            if feature not in ("gene", "exon"):
                continue
            gene_id = fields[8].split('gene_id "')[1].split('"')[0]
            if gene_id not in gene_ids:
                continue
            start, end = int(fields[3]), int(fields[4])
            if feature == "gene":
                strand = fields[6]
                tss = start if strand == "+" else end
                genes[gene_id] = (fields[0], start, end, strand, tss)
            else:
                exons[gene_id].append((start, end))

    for gene_id, intervals in exons.items():
        merged = []
        for start, end in sorted(set(intervals)):
            if merged and start <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
            else:
                merged.append((start, end))
        exons[gene_id] = merged
    return genes, exons


def classify_pair(lnc, gene, genes, exons):
    if lnc not in genes or gene not in genes:
        return False, None, None, None, None, None, None
    chr_a, start_a, end_a, strand_a, tss_a = genes[lnc]
    chr_b, start_b, end_b, strand_b, tss_b = genes[gene]
    same_chr = chr_a == chr_b
    body = same_chr and max(start_a, start_b) <= min(end_a, end_b)
    exon = False
    if body:
        exons_a, exons_b = exons[lnc], exons[gene]
        i = j = 0
        while i < len(exons_a) and j < len(exons_b):
            start_a, end_a = exons_a[i]
            start_b, end_b = exons_b[j]
            if max(start_a, start_b) <= min(end_a, end_b):
                exon = True
                break
            if end_a < end_b:
                i += 1
            else:
                j += 1

    distance = abs(tss_a - tss_b)
    same_strand = strand_a == strand_b
    divergent = same_chr and not same_strand and distance <= 1000 and (
        (strand_a == "-" and tss_a <= tss_b) or (strand_b == "-" and tss_b <= tss_a)
    )
    return (
        True, same_chr, distance if same_chr else None,
        same_strand if same_chr else None, body, exon, divergent,
    )


def is_excluded(frame):
    return frame.body_overlap.eq(True) | frame.divergent.eq(True)


def genomic_summary(pairs, axes):
    groups = [axes, pairs[pairs.inferred == 1], pairs[pairs.inferred == 0]]
    metrics = [
        "Total", "Same chromosome", "Different chromosomes",
        "Same strand (same chromosome)", "Opposite strand (same chromosome)",
        "Gene-body overlap", "Exonic overlap", "Divergent pair",
        "Excluded (overlap or divergent)", "Retained", "TSS distance Q1 (bp)",
        "TSS distance median (bp)", "TSS distance Q3 (bp)",
    ]
    columns = {"Metric": metrics}
    for label, group in zip(
        ("Tissue-specific axes", "Inferred unique pairs", "Background unique pairs"), groups
    ):
        same_chr = group.same_chr.eq(True).sum()
        same_strand = group.same_strand.eq(True).sum()
        excluded = is_excluded(group).sum()
        quartiles = group.distance.describe(percentiles=[0.25, 0.5, 0.75])
        columns[label] = [
            len(group), same_chr, group.same_chr.eq(False).sum(), same_strand,
            same_chr - same_strand, group.body_overlap.eq(True).sum(),
            group.exon_overlap.eq(True).sum(), group.divergent.eq(True).sum(),
            excluded, len(group) - excluded, quartiles["25%"],
            quartiles["50%"], quartiles["75%"],
        ]
    return pd.DataFrame(columns)


def characterize(table_s3, gtf, output_dir):
    workbook = openpyxl.load_workbook(table_s3, read_only=True, data_only=True)
    try:
        pair_sheet = workbook["eLncRNA-eGene pairs"]
        pair_sheet.reset_dimensions()
        pair_rows = [
            row[:11] for row in pair_sheet.iter_rows(min_row=3, values_only=True)
            if row[0] and str(row[0]).startswith("ENSG")
        ]
        pairs = pd.DataFrame(pair_rows, columns=PAIR_COLUMNS)
        print("pairs", len(pairs), pairs.inferred.sum(), flush=True)
        gene_ids = set(pairs.lnc) | set(pairs.gene)
        genes, exons = read_annotation(gtf, gene_ids)
        print("mapping", len(genes), len(gene_ids), flush=True)
        pairs[ANNOTATION_COLUMNS] = pd.DataFrame(
            [classify_pair(lnc, gene, genes, exons) for lnc, gene in zip(pairs.lnc, pairs.gene)]
        )
        pairs.to_csv(output_dir / "R2P8_pair_annotations.csv", index=False)

        axis_sheet = workbook["BN+PCT+bidirectional inference"]
        axis_sheet.reset_dimensions()
        axis_rows = [
            (row[0], row[2], row[4])
            for row in axis_sheet.iter_rows(min_row=6, max_col=9, values_only=True)
            if row[0] and str(row[0]).startswith("ENSG") and row[8] == 1
        ]
        print("axes", len(axis_rows), flush=True)
        axes = pd.DataFrame(axis_rows, columns=["lnc", "gene", "tissue"]).merge(
            pairs, on=["lnc", "gene"], validate="many_to_one"
        )
        print("axis count", len(axes), flush=True)
        axes.to_csv(output_dir / "R2P8_axis_annotations.csv", index=False)
        genomic_summary(pairs, axes).to_csv(output_dir / "R2P8_genomic_summary.csv", index=False)
    finally:
        workbook.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table-s3", type=Path, required=True)
    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    characterize(args.table_s3, args.gtf, args.output_dir)
