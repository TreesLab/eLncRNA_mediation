"""Sensitivity analysis excluding complex LD regions."""

import argparse
import gzip
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd


# Genome Analysis Wiki revision 15179. PLINK ranges are 1-based and inclusive.
SOURCE_INTERVALS = """1 48000000 52000000
2 86000000 100500000
2 134500000 138000000
2 183000000 190000000
3 47500000 50000000
3 83500000 87000000
3 89000000 97500000
5 44500000 50500000
5 98000000 100500000
5 129000000 132000000
5 135500000 138500000
6 25000000 35000000
6 57000000 64000000
6 140000000 142500000
7 55000000 66000000
8 7000000 13000000
8 43000000 50000000
8 112000000 115000000
10 37000000 43000000
11 46000000 57000000
11 87500000 90500000
12 33000000 40000000
12 109500000 112000000
20 32000000 34500000
X 14150264 16650264
X 25650264 28650264
X 33150264 35650264
X 55133704 60500000
X 65133704 67633704
X 71633704 77580511
X 80080511 86080511
X 100580511 103080511
X 125602146 128102146
X 129102146 131602146"""

NAMED_REGIONS = [
    ("MHC", "chr6", 25391792, 33424245),
    ("17q21.31", "chr17", 45495836, 46707123),
    ("8p23.1", "chr8", 7064966, 12716088),
]
CONVERSION_COLUMNS = [
    "region", "source_build", "chr", "source_start", "source_end",
    "start_GRCh38", "end_GRCh38", "mapped_fraction", "chain_id", "blocks",
    "second_chain_fraction",
]
AXIS_KEYS = ["lnc", "gene", "tissue"]
COUNT_COLUMNS = [
    "Excluded regions", "Inferred", "Cancer-associated", "Direction-consistent",
]


def read_same_chromosome_chains(path):
    """Group alignment chains by chromosome and store their blocks."""
    chains_by_chromosome = defaultdict(list)
    with gzip.open(path, "rt") as stream:
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "chain":
                (
                    _, score, source_chromosome, _, source_strand, source_start, _,
                    destination_chromosome, destination_size, destination_strand,
                    destination_start, _, chain_id,
                ) = fields
                assert source_strand == "+"
                source_position = int(source_start)
                destination_position = int(destination_start)
                destination_size = int(destination_size)
                blocks = []
                if source_chromosome == destination_chromosome:
                    chains_by_chromosome[source_chromosome].append(
                        (int(score), chain_id, blocks)
                    )
            else:
                block_length = int(fields[0])
                blocks.append((
                    source_position, source_position + block_length, destination_position,
                    destination_size, destination_strand,
                ))
                source_position += block_length
                destination_position += block_length
                if len(fields) == 3:
                    source_position += int(fields[1])
                    destination_position += int(fields[2])
    return chains_by_chromosome


def convert_source_intervals(input_dir):
    """Map each interval and record the coverage of its two best chains."""
    chains = {
        build: read_same_chromosome_chains(input_dir / f"{build}ToHg38.over.chain.gz")
        for build in ("hg18", "hg19")
    }
    conversions = []
    for index, line in enumerate(SOURCE_INTERVALS.splitlines(), start=1):
        chromosome, start, end = line.split()
        chromosome = f"chr{chromosome}"
        start, end = int(start), int(end)
        source_build = "hg18" if chromosome == "chrX" else "hg19"
        candidates = []
        for score, chain_id, blocks in chains[source_build][chromosome]:
            mapped_pieces = []
            for block_start, block_end, destination, destination_size, strand in blocks:
                # Intersect the 1-based inclusive interval with 0-based half-open blocks.
                overlap_start = max(block_start, start - 1)
                overlap_end = min(block_end, end)
                if overlap_start >= overlap_end:
                    continue
                mapped_start = destination + overlap_start - block_start
                mapped_end = destination + overlap_end - block_start
                if strand == "-":
                    mapped_start, mapped_end = (
                        destination_size - mapped_end, destination_size - mapped_start,
                    )
                mapped_pieces.append((overlap_start, overlap_end, mapped_start, mapped_end))
            if mapped_pieces:
                covered_bases = sum(end - start for start, end, _, _ in mapped_pieces)
                candidates.append((covered_bases, score, chain_id, mapped_pieces))

        # Preserve descending tuple order, including the string chain ID on ties.
        candidates.sort(reverse=True)
        covered_bases, _, chain_id, mapped_pieces = candidates[0]
        # Use the envelope of all mapped pieces, including for partially mapped regions.
        mapped_start = min(piece[2] for piece in mapped_pieces) + 1
        mapped_end = max(piece[3] for piece in mapped_pieces)
        interval_length = end - start + 1
        second_chain_fraction = candidates[1][0] / interval_length if len(candidates) > 1 else 0
        conversions.append([
            f"LD{index:02}", source_build, chromosome, start, end, mapped_start, mapped_end,
            covered_bases / interval_length, chain_id, len(mapped_pieces), second_chain_fraction,
        ])
    return pd.DataFrame(conversions, columns=CONVERSION_COLUMNS)


def read_archived_conversions(path):
    """Read the converted intervals after the three named GRCh38 regions."""
    regions = pd.read_csv(path, dtype={"chain_id": str}).iloc[3:].copy()
    conversions = regions[CONVERSION_COLUMNS].copy()
    conversions["blocks"] = conversions["blocks"].astype(int)
    conversions["chain_id"] = conversions["chain_id"].astype(float).astype(int).astype(str)
    return conversions


def read_gene_bodies(path):
    """Read the inclusive gene coordinates keyed by versioned GENCODE ID."""
    gene_bodies = {}
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if fields[2] == "gene":
                gene_id = re.search('gene_id "([^"]+)"', fields[8])[1]
                gene_bodies[gene_id] = (fields[0], int(fields[3]), int(fields[4]))
    return gene_bodies


def flag_excluded_axes(axes, gene_bodies, regions):
    """Flag each axis where a gene body or a supporting SNP overlaps a region."""
    for name, chromosome, region_start, region_end in regions:
        def overlaps_region(axis):
            loci = [gene_bodies[axis.lnc], gene_bodies[axis.gene]]
            for snp in axis.supporting_SNPs.split(";"):
                snp_chromosome, position, *_ = snp.split("_")
                position = int(position)
                loci.append((snp_chromosome, position, position))
            return any(
                locus_chromosome == chromosome and start <= region_end and end >= region_start
                for locus_chromosome, start, end in loci
            )

        axes[name] = axes.apply(overlaps_region, axis=1)


def count_retained_axes(axes, cancer_assignments, region_names, conversions):
    """Count tissue-specific and distinct cancer axes in each exclusion scenario."""
    cancer_axes = cancer_assignments.merge(
        axes[AXIS_KEYS + region_names],
        on=AXIS_KEYS,
        validate="many_to_one",
        how="left",
        indicator=True,
    )
    assert (cancer_axes["_merge"] == "both").all()

    named_regions = [region[0] for region in NAMED_REGIONS]
    high_coverage_regions = conversions.loc[conversions["mapped_fraction"] >= 0.95, "region"]
    scenarios = [
        ("None", []),
        ("MHC", ["MHC"]),
        ("17q21.31", ["17q21.31"]),
        ("MHC + 17q21.31", ["MHC", "17q21.31"]),
        ("Three named regions", named_regions),
        ("All converted envelopes + named regions", region_names),
        ("High coverage (>=95%) envelopes + named regions",
         named_regions + high_coverage_regions.tolist()),
    ]
    counts = []
    for label, excluded_regions in scenarios:
        retained_axes = axes[~axes[excluded_regions].any(axis=1)]
        retained_cancer_axes = cancer_axes[~cancer_axes[excluded_regions].any(axis=1)]
        direction_consistent = retained_cancer_axes.loc[
            retained_cancer_axes["direction"].notna(), "cancer_axis"
        ]
        counts.append([
            label, len(retained_axes), retained_cancer_axes["cancer_axis"].nunique(),
            direction_consistent.nunique(),
        ])
    return pd.DataFrame(counts, columns=COUNT_COLUMNS)


def main():
    parser = argparse.ArgumentParser(description="Sensitivity analysis excluding complex LD regions")
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--axes", type=Path)
    parser.add_argument("--cancer-rows", type=Path)
    parser.add_argument("--gtf", type=Path)
    parser.add_argument("--expected-direction", type=int, default=641)
    parser.add_argument(
        "--archived-regions", type=Path,
        help="Replay using archived GRCh38 intervals instead of reconverting chains",
    )
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    if args.archived_regions:
        conversions = read_archived_conversions(args.archived_regions)
    else:
        conversions = convert_source_intervals(args.inputs)
        print(conversions.to_string(index=False))
    conversions.to_csv(args.output_dir / "complex_ld_conversion_qc.csv", index=False)

    converted_regions = conversions[["region", "chr", "start_GRCh38", "end_GRCh38"]]
    regions = NAMED_REGIONS + list(converted_regions.itertuples(index=False, name=None))
    region_names = [region[0] for region in regions]

    axes = pd.read_csv(args.axes or args.inputs / "tissue_specific_axes.csv")
    cancer_assignments = pd.read_csv(args.cancer_rows or args.inputs / "cancer_axis_assignments.csv")
    gene_bodies = read_gene_bodies(args.gtf or args.inputs / "gencode.v36.annotation.gtf.gz")
    assert not axes.duplicated(AXIS_KEYS).any()
    assert len(axes) == 6664
    flag_excluded_axes(axes, gene_bodies, regions)

    retention = count_retained_axes(axes, cancer_assignments, region_names, conversions)
    assert list(retention.iloc[0, 1:]) == [6664, 1750, args.expected_direction]
    print(retention.to_string(index=False))
    retention.to_csv(args.output_dir / "complex_ld_retention_counts.csv", index=False)
    axes[AXIS_KEYS + ["supporting_SNPs"] + region_names].to_csv(
        args.output_dir / "complex_ld_exclusion_flags.csv", index=False
    )


if __name__ == "__main__":
    main()
