"""Map gene TSSs to hg19 and extract local copy numbers from TCGA segments."""

import csv
import gzip
import io
import os
import sys
import zipfile
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_deps"))

import numpy as np
import pandas as pd

from prepare import BASE, CACHE, RES


def read_chain_blocks(chain_path):
    blocks = defaultdict(list)
    with gzip.open(chain_path, "rt") as source:
        for line in source:
            fields = line.split()
            if not fields:
                continue

            if fields[0] == "chain":
                # The chain's target is hg38 and its query is hg19.
                hg38_chromosome = fields[2].removeprefix("chr")
                hg38_start = int(fields[5])
                hg19_chromosome = fields[7].removeprefix("chr")
                hg19_size = int(fields[8])
                hg19_strand = fields[9]
                hg19_start = int(fields[10])
                continue

            size = int(fields[0])
            blocks[hg38_chromosome].append((
                hg38_start,
                hg38_start + size,
                hg19_chromosome,
                hg19_start,
                hg19_size,
                hg19_strand,
            ))
            if len(fields) == 3:
                hg38_start += size + int(fields[1])
                hg19_start += size + int(fields[2])
    return blocks


def map_gene_tss(genes, blocks):
    mapping = []
    points_by_chromosome = defaultdict(list)
    for gene in genes.itertuples():
        # Convert the one-based TSS to a zero-based chain coordinate.
        hg38_tss = gene.start if gene.strand == "+" else gene.end
        position = hg38_tss - 1
        chromosome = str(gene.chrom)
        hits = set()
        for start, end, hg19_chromosome, hg19_start, hg19_size, hg19_strand in blocks[chromosome]:
            if start <= position < end and hg19_chromosome == chromosome:
                hg19_position = hg19_start + position - start
                if hg19_strand != "+":
                    hg19_position = hg19_size - hg19_position - 1
                hits.add((hg19_chromosome, hg19_position + 1))

        if len(hits) == 1:
            hg19_chromosome, hg19_tss = next(iter(hits))
            points_by_chromosome[hg19_chromosome].append((hg19_tss, gene.gene))
            mapping.append({
                "gene": gene.gene,
                "chrom": hg19_chromosome,
                "hg38_TSS": hg38_tss,
                "hg19_TSS": hg19_tss,
                "status": "unique",
            })
        else:
            mapping.append({
                "gene": gene.gene,
                "chrom": gene.chrom,
                "hg38_TSS": hg38_tss,
                "hg19_TSS": np.nan,
                "status": "unmapped_or_ambiguous",
            })

    for points in points_by_chromosome.values():
        points.sort()
    return mapping, points_by_chromosome


def extract_copy_numbers(segments_path, patients, points_by_chromosome):
    positions_by_chromosome = {
        chromosome: [position for position, gene in points]
        for chromosome, points in points_by_chromosome.items()
    }
    copy_numbers = defaultdict(dict)
    conflicts = set()
    with zipfile.ZipFile(segments_path) as archive:
        with io.TextIOWrapper(archive.open(archive.namelist()[0])) as source:
            for segment in csv.DictReader(source, delimiter="\t"):
                sample = segment["Sample"]
                patient = sample[:12]
                if patient not in patients or sample[13:15] != "01":
                    continue
                if not segment["Chromosome"] or not segment["Start"] or not segment["End"]:
                    continue

                chromosome = str(int(float(segment["Chromosome"])))
                positions = positions_by_chromosome.get(chromosome, [])
                # Include TSSs on both segment endpoints.
                left = bisect_left(positions, float(segment["Start"]))
                right = bisect_right(positions, float(segment["End"]))
                if left == right:
                    continue
                try:
                    value = float(segment["Modal_Total_CN"])
                except ValueError:
                    continue

                patient_copy_numbers = copy_numbers[patient]
                for _, gene in points_by_chromosome[chromosome][left:right]:
                    if gene in patient_copy_numbers and patient_copy_numbers[gene] != value:
                        conflicts.add((patient, gene))
                    patient_copy_numbers[gene] = value

    # Drop a patient-gene value if overlapping segments disagree.
    for patient, gene in conflicts:
        copy_numbers[patient].pop(gene, None)
    return pd.DataFrame.from_dict(copy_numbers, orient="index"), len(conflicts)


def main():
    source_tables = Path(os.environ.get("CONFOUND_TABLE_DIR", RES))
    chain_path = Path(os.environ.get("CONFOUND_CHAIN", CACHE / "hg38ToHg19.over.chain.gz"))
    cna_path = Path(os.environ.get("CONFOUND_CNA_PATH", CACHE / "tcga.cna.tsv.gz"))
    RES.mkdir(parents=True, exist_ok=True)
    cna_path.parent.mkdir(parents=True, exist_ok=True)
    genes = pd.read_csv(source_tables / "gene_coordinates_hg38.tsv", sep="\t")
    blocks = read_chain_blocks(chain_path)
    mapping, points_by_chromosome = map_gene_tss(genes, blocks)
    pd.DataFrame(mapping).to_csv(RES / "cna_coordinate_mapping.tsv", sep="\t", index=False)

    patients = set(pd.read_csv(BASE / "TCGA_ESTIMATE_scores.csv").Patient_ID)
    segments_path = BASE / "TCGA somatic CNA/TCGA_mastercalls.abs_segtabs.fixed.txt.zip"
    copy_numbers, conflict_count = extract_copy_numbers(segments_path, patients, points_by_chromosome)
    copy_numbers.to_csv(cna_path, sep="\t", compression="gzip")

    mapped_genes = sum(record["status"] == "unique" for record in mapping)
    print(
        "CNA_COMPLETE", copy_numbers.shape, "mapped_genes", mapped_genes,
        "conflicts", conflict_count, flush=True,
    )


if __name__ == "__main__":
    main()
