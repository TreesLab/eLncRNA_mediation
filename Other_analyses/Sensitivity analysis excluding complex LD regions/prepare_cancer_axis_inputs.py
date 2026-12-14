"""Extract the existing cancer-axis assignments from the revised Table S5."""

import argparse
import csv
from pathlib import Path

from openpyxl import load_workbook


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table-s5", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    workbook = load_workbook(args.table_s5, read_only=True, data_only=True)
    try:
        sheet = workbook["Tiered axes"]
        rows = sheet.iter_rows(min_row=3, max_col=62, values_only=True)
        header = next(rows)
        columns = (0, 6, 12, 14, 55, 56, 61)
        expected = ("gene_id", "gene_id", "Tissue", "Matched TCGA cancer type",
                    "eLncRNA-eGene-cancer axes", "Tiers 1~4", "Tiers 1~3")
        if tuple(header[i] for i in columns) != expected:
            raise ValueError("Unexpected Table S5 columns; use the documented 641-axis version.")

        records = []
        id_to_label = {}
        label_to_id = {}
        direction_ids = set()
        for row in rows:
            lnc, gene, tissue, cancer, label, tier, direction = (row[i] for i in columns)
            if not all((lnc, gene, tissue)):
                continue
            if label:
                key = lnc, gene, cancer
                if id_to_label.setdefault(key, label) != label or label_to_id.setdefault(label, key) != key:
                    raise ValueError(f"Ambiguous cancer-axis label: {label!r}")
                if direction:
                    direction_ids.add(key)
            records.append((lnc, gene, tissue, label, tier, direction))
    finally:
        workbook.close()

    observed = len(records), len(id_to_label), len(direction_ids)
    if observed != (9329, 1750, 641):
        raise ValueError(f"Unexpected Table S5 row/axis counts: {observed}.")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["lnc", "gene", "tissue", "cancer_axis", "tier", "direction"])
        writer.writerows(records)
    print(f"Table S5: {observed[0]:,} rows; {observed[1]:,} cancer-associated axes; "
          f"{observed[2]:,} direction-consistent axes")


if __name__ == "__main__":
    main()
