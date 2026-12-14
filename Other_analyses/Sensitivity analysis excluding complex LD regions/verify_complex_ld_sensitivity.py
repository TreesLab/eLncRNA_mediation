"""Check recorded and rerun complex LD sensitivity counts and write the five submission rows."""

import argparse
import csv
import math
from pathlib import Path


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, default=Path("inputs"))
    parser.add_argument("--regions", type=Path, default=Path("reference/complex_ld_regions.csv"))
    parser.add_argument("--cancer-rows", type=Path)
    args = parser.parse_args()
    regions = read_csv(args.regions)
    conversions = read_csv(args.results / "complex_ld_conversion_qc.csv")
    flag_rows = read_csv(args.results / "complex_ld_exclusion_flags.csv")
    annotations = read_csv(args.cancer_rows or args.inputs / "cancer_axis_assignments.csv")
    summary = read_csv(args.results / "complex_ld_retention_counts.csv")
    assert len(regions) == 37 and len(conversions) == 34 and len(summary) == 7
    for actual, expected in zip(conversions, regions[3:], strict=True):
        for field, value in actual.items():
            saved = expected[field]
            if field in {"chain_id", "blocks"}:
                assert int(value) == int(float(saved)), (field, value, saved)
            elif "fraction" in field:
                assert math.isclose(float(value), float(saved), rel_tol=1e-9, abs_tol=1e-12), (
                    field, value, saved
                )
            else:
                assert value == saved, (field, value, saved)

    def key(row):
        return row["lnc"], row["gene"], row["tissue"]

    flags = {key(row): row for row in flag_rows}
    assert len(flag_rows) == len(flags) == 6664 and len(annotations) == 9329
    assert all(key(row) in flags for row in annotations)
    names = [row["region"] for row in regions]
    assert names[:3] == ["MHC", "17q21.31", "8p23.1"]
    conditions = [
        [], ["MHC"], ["17q21.31"], ["MHC", "17q21.31"], names[:3], names,
        names[:3] + [row["region"] for row in conversions if float(row["mapped_fraction"]) >= 0.95],
    ]
    measures = ["Inferred", "Cancer-associated", "Direction-consistent"]
    for result, excluded in zip(summary, conditions, strict=True):
        retained = {axis for axis, flags_row in flags.items()
                    if not any(flags_row[name] == "True" for name in excluded)}
        rows = [row for row in annotations if key(row) in retained and row["cancer_axis"]]
        counts = (len(retained), len({row["cancer_axis"] for row in rows}),
                  len({row["cancer_axis"] for row in rows if row["direction"]}))
        assert counts == tuple(int(result[measure]) for measure in measures), (result, counts)
    assert tuple(int(summary[0][measure]) for measure in measures) == (6664, 1750, 641)

    submission_rows = [
        (0, "None"), (1, "MHC"), (2, "17q21.31 inversion"),
        (3, "MHC + 17q21.31 inversion"), (5, "All examined complex LD regions"),
    ]
    target = args.results / "TableS3_LD_sensitivity.csv"
    with target.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow([
            "Excluded genomic regions", "Inferred eLncRNA-mediated axes, n (%)",
            "Cancer-associated axes, n (%)", "Direction-consistent axes, n (%)",
        ])
        for index, label in submission_rows:
            values = [int(summary[index][measure]) for measure in measures]
            denominator = [int(summary[0][measure]) for measure in measures]
            writer.writerow([label, *[f"{n:,} ({100 * n / den:.1f})"
                                     for n, den in zip(values, denominator, strict=True)]])
    print("Verified 34 conversions, 37 intervals, 6,664 exclusion records and seven scenarios.")
    print(target)


if __name__ == "__main__":
    main()
