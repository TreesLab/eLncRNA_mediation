"""Run the archived enrichment procedure and export the four submission worksheets."""

import argparse
from itertools import zip_longest
import math
from pathlib import Path

import numpy as np
from openpyxl import Workbook, load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
import pandas as pd
from scipy.stats import fisher_exact, hypergeom
from scipy.stats.contingency import odds_ratio

from Genomic_characterization import is_excluded


SEED = 20261126
PERMUTATIONS = 1_000_000
RESOURCES = {
    "LncRNA2Target": "LncRNA2Target v3.0",
    "LncTarD": "LncTarD 2.0",
    "Union": "Nonredundant union",
    "ENCORI1": "ENCORI (ExpNum >= 1)",
    "ENCORI2": "ENCORI (ExpNum >= 2)",
}
IDENTIFIERS = {
    "lnc": "eLncRNA Ensembl ID", "lnc_symbol": "eLncRNA symbol",
    "gene": "eGene Ensembl ID", "gene_symbol": "eGene symbol",
}
CONFIGURATION = {
    "same_chr": "Same chromosome", "distance": "TSS distance (bp)",
    "same_strand": "Same strand", "body_overlap": "Gene-body overlap",
    "exon_overlap": "Exonic overlap", "divergent": "Divergent pair",
}
ENRICHMENT = {
    "set": "Pair set", "resource": "External resource",
    "inferred_hit": "Inferred overlap", "inferred_no": "Inferred nonoverlap",
    "background_hit": "Background overlap", "background_no": "Background nonoverlap",
    "OR": "Conditional OR", "CI_low": "Exact 95% CI lower",
    "CI_high": "Exact 95% CI upper", "Fisher_P": "Fisher P (two-sided)",
    "MC_P": "Empirical P", "exact_stratified_P": "Exact stratified P",
}


def stratified_tail(pairs, resource, observed):
    strata = pairs.groupby("lnc").agg(
        N=("inferred", "size"), n=("inferred", "sum"), K=(resource, "sum")
    )
    distribution = np.array([1.0])
    offset = 0
    for population, draws, hits in strata.itertuples(index=False, name=None):
        if not draws or not hits:
            continue
        lower = max(0, draws + hits - population)
        upper = min(draws, hits)
        offset += lower
        pmf = hypergeom.pmf(np.arange(lower, upper + 1), population, hits, draws)
        distribution = np.convolve(distribution, pmf)
    distribution = np.maximum(distribution, 0)
    distribution /= distribution.sum()
    return distribution[max(0, observed - offset):].sum()


def sensitivity(pairs):
    results = []
    rng = np.random.default_rng(SEED)
    filtered = pairs[pairs.mapped & ~is_excluded(pairs)]
    for label, subset in [("Original", pairs), ("Filtered", filtered)]:
        for resource in RESOURCES:
            counts = pd.crosstab(subset.inferred, subset[resource]).reindex(
                index=[1, 0], columns=[1, 0], fill_value=0
            ).to_numpy()
            odds = odds_ratio(counts, kind="conditional")
            ci = odds.confidence_interval(confidence_level=0.95)
            fisher_p = fisher_exact(counts, alternative="two-sided").pvalue
            exact_p = stratified_tail(subset, resource, counts[0, 0])
            exceedances = int(rng.binomial(PERMUTATIONS, exact_p))
            results.append([
                label, resource, *counts.flatten(), odds.statistic,
                ci.low, ci.high, fisher_p, exact_p, exceedances,
                (exceedances + 1) / (PERMUTATIONS + 1),
            ])
    return pd.DataFrame(results, columns=[
        "set", "resource", "inferred_hit", "inferred_no", "background_hit", "background_no",
        "OR", "CI_low", "CI_high", "Fisher_P", "exact_stratified_P", "MC_exceedances", "MC_P",
    ])


def write_sheet(workbook, title, frame):
    sheet = workbook.create_sheet(title)
    sheet.freeze_panes = "A2"
    sheet.auto_filter.ref = f"A1:{get_column_letter(len(frame.columns))}{len(frame) + 1}"
    headings = []
    for index, name in enumerate(frame.columns, 1):
        width = 38 if name == "Metric" else max(14, len(name) + 3)
        sheet.column_dimensions[get_column_letter(index)].width = width
        cell = WriteOnlyCell(sheet, value=name)
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="244062")
        cell.alignment = Alignment(wrap_text=True)
        headings.append(cell)
    sheet.append(headings)
    for row in frame.itertuples(index=False, name=None):
        sheet.append([None if pd.isna(value) else value for value in row])


def submission_workbook(summary, enrichment, axes, pairs, output):
    workbook = Workbook(write_only=True)
    write_sheet(workbook, "Genomic summary", summary)
    formatted_enrichment = enrichment.copy()
    formatted_enrichment["resource"] = formatted_enrichment.resource.map(RESOURCES)
    write_sheet(workbook, "Enrichment sensitivity",
                formatted_enrichment[list(ENRICHMENT)].rename(columns=ENRICHMENT))
    for title, source, schema in [
        ("Axis annotations", axes, {**IDENTIFIERS, "tissue": "QTL tissue",
                                     **CONFIGURATION, "excluded": "Excluded"}),
        ("Unique pair annotations", pairs, {**IDENTIFIERS, **CONFIGURATION,
                                             "inferred": "Inferred pair", **RESOURCES,
                                             "excluded": "Excluded"}),
    ]:
        formatted = source.assign(excluded=is_excluded(source))
        write_sheet(workbook, title, formatted[list(schema)].rename(columns=schema))
    workbook.save(output)


def verify_workbook(output, reference):
    actual = load_workbook(output, read_only=True, data_only=True)
    expected = load_workbook(reference, read_only=True, data_only=True)
    try:
        if actual.sheetnames != expected.sheetnames:
            raise ValueError(f"Worksheet order differs: {actual.sheetnames!r}")
        for name in actual.sheetnames:
            actual_sheet = actual[name]
            expected_sheet = expected[name]
            expected_width = expected_sheet.max_column
            rows = zip_longest(actual_sheet.values, expected_sheet.values)
            for row_number, (new_row, old_row) in enumerate(rows, 1):
                if new_row is None or old_row is None or len(new_row) > expected_width:
                    raise ValueError(f"{name}: unexpected shape at row {row_number}")
                new_row = tuple(new_row) + (None,) * (expected_width - len(new_row))
                for column, (new, old) in enumerate(zip(new_row, old_row), 1):
                    if (
                        name == "Enrichment sensitivity" and row_number > 1 and column >= 7
                        and isinstance(new, (float, int)) and isinstance(old, (float, int))
                    ):
                        match = math.isclose(new, old, rel_tol=1e-12, abs_tol=0)
                    else:
                        match = new == old and (isinstance(new, bool) == isinstance(old, bool))
                    if not match:
                        address = f"{get_column_letter(column)}{row_number}"
                        raise ValueError(f"{name}!{address}: actual {new!r}, expected {old!r}")
            print(f"{name}: matched {row_number - 1:,} data rows", flush=True)
    finally:
        actual.close()
        expected.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="Optional reference workbook for value checks")
    args = parser.parse_args()
    output_dir = args.output_dir
    pair_annotations = pd.read_csv(output_dir / "R2P8_pair_annotations.csv", keep_default_na=False,
                                   na_values=[""])
    axis_annotations = pd.read_csv(output_dir / "R2P8_axis_annotations.csv", keep_default_na=False,
                                   na_values=[""])
    summary = pd.read_csv(output_dir / "R2P8_genomic_summary.csv")
    enrichment = sensitivity(pair_annotations)
    enrichment.to_csv(output_dir / "R2P8_enrichment.csv", index=False)
    output = output_dir / "R2P8_R3P5_submission_tables.xlsx"
    submission_workbook(summary, enrichment, axis_annotations, pair_annotations, output)
    if args.reference:
        verify_workbook(output, args.reference)
