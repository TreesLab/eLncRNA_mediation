import argparse
from collections import defaultdict
from dataclasses import dataclass
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


PERMUTATIONS = 1_000_000
SEED = 20261127
TIER_RANK = {"T1": 0, "T2-1": 1, "T2-2": 2, "T3": 3}
TIER_3_RANK = TIER_RANK["T3"]

# Zero-based columns in the Tiered axes worksheet.
HEADER_ROWS = 3
LNCRNA_ID = 0
EGENE_ID = 6
TISSUE = 12
QTL_SOURCE = 13
MATCHED_CANCER = 14
SPEARMAN_RHO = 15
GTEX_SOURCE = 2
LNCRNA_GENETIC_CANCER = 20
EGENE_GENETIC_CANCER = 32
LNCRNA_GENETIC_START = 22
EGENE_GENETIC_START = 34
LNCRNA_GENETIC_METHODS = 57
EGENE_GENETIC_METHODS = 59
LNCRNA_PRIMARY_SURVIVAL = 41
LNCRNA_PRIMARY_DE = 43
LNCRNA_SECONDARY_SURVIVAL = 44
LNCRNA_SECONDARY_DE = 46
LNCRNA_DE_SIGNIFICANT = 47
EGENE_PRIMARY_SURVIVAL = 48
EGENE_PRIMARY_DE = 50
EGENE_SECONDARY_SURVIVAL = 51
EGENE_SECONDARY_DE = 53
EGENE_DE_SIGNIFICANT = 54
ELIGIBLE_TIER = 56
REPORTED_CONSISTENCY_TYPES = 62

GENETIC_EFFECT_OFFSETS = ((0, "SPX"), (2, "MR"), (4, "SMR"))
SIGN_MASKS = ((1, -1), (2, 1))

ANALYSIS_NAMES = (
    "All Tier 1-3 (subtype-specific)",
    "Tier 1-2 (eligible highest tier)",
    "Tier 3 (eligible highest tier)",
    "Genetic-only G-G",
    "Pooled lung sensitivity",
    "At least one directional genetic association",
)

PERMUTATION_CPP = r"""#include <algorithm>
#include <iostream>
#include <random>
#include <utility>
#include <vector>

struct Edge {
    int unit;
    int axis;
    int subtype_mask;
    int genetic_only_mask;
    int pooled_mask;
    int any_genetic_mask;
};

constexpr int TIER_3_RANK = 3;
constexpr int ANALYSIS_COUNT = 6;
constexpr int SUBTYPE_CONSISTENCY = 1;
constexpr int GENETIC_ONLY_CONSISTENCY = 2;
constexpr int POOLED_CONSISTENCY = 4;
constexpr int ANY_GENETIC_CONSISTENCY = 8;

int main() {
    int unit_count, axis_count, group_count, edge_count, permutations, seed;
    std::cin >> unit_count >> axis_count >> group_count >> edge_count >> permutations >> seed;

    std::vector<int> signs(unit_count);
    for (int& sign : signs) {
        std::cin >> sign;
    }

    std::vector<int> highest_tiers(axis_count);
    for (int& tier : highest_tiers) {
        std::cin >> tier;
    }

    std::vector<std::vector<int>> groups(group_count);
    for (auto& group : groups) {
        int size;
        std::cin >> size;
        group.resize(size);
        for (int& unit : group) {
            std::cin >> unit;
        }
    }

    std::vector<Edge> edges(edge_count);
    for (auto& edge : edges) {
        std::cin >> edge.unit >> edge.axis >> edge.subtype_mask >> edge.genetic_only_mask
                 >> edge.pooled_mask >> edge.any_genetic_mask;
    }

    std::vector<std::vector<long long>> histogram(
        ANALYSIS_COUNT, std::vector<long long>(axis_count + 1)
    );
    std::vector<unsigned char> consistency(axis_count);
    std::mt19937 rng(seed);

    // Evaluate the observed signs first, then shuffle each stratum in place.
    for (int iteration = -1; iteration < permutations; ++iteration) {
        if (iteration >= 0) {
            for (const auto& group : groups) {
                for (int index = static_cast<int>(group.size()) - 1; index > 0; --index) {
                    std::uniform_int_distribution<int> draw(0, index);
                    std::swap(signs[group[index]], signs[group[draw(rng)]]);
                }
            }
        }

        std::fill(consistency.begin(), consistency.end(), 0);
        for (const auto& edge : edges) {
            int sign_mask = signs[edge.unit] > 0 ? 2 : 1;
            if (edge.subtype_mask & sign_mask) {
                consistency[edge.axis] |= SUBTYPE_CONSISTENCY;
            }
            if (edge.genetic_only_mask & sign_mask) {
                consistency[edge.axis] |= GENETIC_ONLY_CONSISTENCY;
            }
            if (edge.pooled_mask & sign_mask) {
                consistency[edge.axis] |= POOLED_CONSISTENCY;
            }
            if (edge.any_genetic_mask & sign_mask) {
                consistency[edge.axis] |= ANY_GENETIC_CONSISTENCY;
            }
        }

        int counts[ANALYSIS_COUNT] = {};
        for (int axis = 0; axis < axis_count; ++axis) {
            if (consistency[axis] & SUBTYPE_CONSISTENCY) {
                ++counts[0];
                ++counts[highest_tiers[axis] < TIER_3_RANK ? 1 : 2];
            }
            if (consistency[axis] & GENETIC_ONLY_CONSISTENCY) {
                ++counts[3];
            }
            if (consistency[axis] & POOLED_CONSISTENCY) {
                ++counts[4];
            }
            if (consistency[axis] & ANY_GENETIC_CONSISTENCY) {
                ++counts[5];
            }
        }

        if (iteration < 0) {
            for (int count : counts) {
                std::cout << count << " ";
            }
            std::cout << "\n";
        } else {
            for (int analysis = 0; analysis < ANALYSIS_COUNT; ++analysis) {
                ++histogram[analysis][counts[analysis]];
            }
        }
    }

    for (int count = 0; count <= axis_count; ++count) {
        std::cout << count;
        for (int analysis = 0; analysis < ANALYSIS_COUNT; ++analysis) {
            std::cout << " " << histogram[analysis][count];
        }
        std::cout << "\n";
    }
}
"""


@dataclass
class PermutationInput:
    signs: list[int]
    highest_tiers: list[int]
    groups: list[list[int]]
    edges: dict[tuple[int, int], list[int]]
    eligible_counts: tuple[int, ...]
    consistent_axes: int


def is_finite_number(value):
    return isinstance(value, (int, float)) and np.isfinite(value)


def direction(value):
    return int(np.sign(value)) if is_finite_number(value) else 0


def consensus(directions):
    nonzero = set(directions) - {0}
    return next(iter(nonzero)) if len(nonzero) == 1 else 0


def genetic_direction(row, start, methods_column):
    methods = str(row[methods_column] or "").split(",")
    return consensus(
        direction(row[start + offset])
        for offset, method in GENETIC_EFFECT_OFFSETS
        if method in methods
    )


def survival_direction(row, start):
    return consensus(
        direction(row[column] - 1)
        for column in (start, start + 1)
        if is_finite_number(row[column])
    )


def expression_direction(row, effect_column, significance_column):
    effect = row[effect_column]
    if row[significance_column] == 1 and is_finite_number(effect) and abs(effect) > 1:
        return direction(effect)
    return 0


def consistency_types(lncrna_evidence, egene_evidence, rho_sign):
    return {
        f"{lncrna_type}-{egene_type}"
        for lncrna_type, lncrna_sign in lncrna_evidence.items()
        for egene_type, egene_sign in egene_evidence.items()
        if lncrna_sign * egene_sign == rho_sign
    }


def record_consistency(row, rho_sign):
    lncrna_genetic = genetic_direction(row, LNCRNA_GENETIC_START, LNCRNA_GENETIC_METHODS)
    egene_genetic = genetic_direction(row, EGENE_GENETIC_START, EGENE_GENETIC_METHODS)
    is_gtex_lung = row[TISSUE] == "lung" and row[QTL_SOURCE] == GTEX_SOURCE

    # Match both genes to the same lung subtype and use genetic effects only in
    # the cancer context identified for that gene.
    contexts = [
        (
            "LUAD" if is_gtex_lung else str(row[MATCHED_CANCER]),
            LNCRNA_PRIMARY_SURVIVAL,
            LNCRNA_PRIMARY_DE,
            EGENE_PRIMARY_SURVIVAL,
            EGENE_PRIMARY_DE,
        )
    ]
    if is_gtex_lung:
        contexts.append(
            (
                "LUSC",
                LNCRNA_SECONDARY_SURVIVAL,
                LNCRNA_SECONDARY_DE,
                EGENE_SECONDARY_SURVIVAL,
                EGENE_SECONDARY_DE,
            )
        )

    observed_types = set()
    subtype_mask = genetic_only_mask = pooled_mask = any_genetic_mask = 0
    for cancer, lncrna_survival, lncrna_de, egene_survival, egene_de in contexts:
        lncrna_genetic_match = lncrna_genetic
        egene_genetic_match = egene_genetic
        if is_gtex_lung:
            if cancer not in str(row[LNCRNA_GENETIC_CANCER] or ""):
                lncrna_genetic_match = 0
            if cancer not in str(row[EGENE_GENETIC_CANCER] or ""):
                egene_genetic_match = 0

        lncrna_evidence = {
            "G": lncrna_genetic_match,
            "S": survival_direction(row, lncrna_survival),
            "DE": expression_direction(row, lncrna_de, LNCRNA_DE_SIGNIFICANT),
        }
        egene_evidence = {
            "G": egene_genetic_match,
            "S": survival_direction(row, egene_survival),
            "DE": expression_direction(row, egene_de, EGENE_DE_SIGNIFICANT),
        }
        for bit, sign in SIGN_MASKS:
            matches = consistency_types(lncrna_evidence, egene_evidence, sign)
            if sign == rho_sign:
                observed_types.update(matches)
            if matches:
                subtype_mask |= bit
            if "G-G" in matches:
                genetic_only_mask |= bit
            if any(match.startswith("G-") or match.endswith("-G") for match in matches):
                any_genetic_mask |= bit

    # The pooled sensitivity uses consensus within each clinical evidence type.
    pooled_lncrna = {
        "G": lncrna_genetic,
        "S": consensus(
            survival_direction(row, column)
            for column in (LNCRNA_PRIMARY_SURVIVAL, LNCRNA_SECONDARY_SURVIVAL)
        ),
        "DE": consensus(
            expression_direction(row, column, LNCRNA_DE_SIGNIFICANT)
            for column in (LNCRNA_PRIMARY_DE, LNCRNA_SECONDARY_DE)
        ),
    }
    pooled_egene = {
        "G": egene_genetic,
        "S": consensus(
            survival_direction(row, column)
            for column in (EGENE_PRIMARY_SURVIVAL, EGENE_SECONDARY_SURVIVAL)
        ),
        "DE": consensus(
            expression_direction(row, column, EGENE_DE_SIGNIFICANT)
            for column in (EGENE_PRIMARY_DE, EGENE_SECONDARY_DE)
        ),
    }
    for bit, sign in SIGN_MASKS:
        if consistency_types(pooled_lncrna, pooled_egene, sign):
            pooled_mask |= bit

    return observed_types, (subtype_mask, genetic_only_mask, pooled_mask, any_genetic_mask)


def read_permutation_input(table_path):
    units = {}
    signs = []
    groups = defaultdict(list)
    axes = {}
    highest_tiers = []
    consistent_axes = set()
    genetic_only_eligible = set()
    any_genetic_eligible = set()
    edges = defaultdict(lambda: [0, 0, 0, 0])

    workbook = openpyxl.load_workbook(table_path, read_only=True, data_only=True)
    try:
        sheet = workbook.active
        sheet.reset_dimensions()
        rows = sheet.iter_rows(min_row=HEADER_ROWS + 1, values_only=True)
        for row_number, row in enumerate(rows, start=HEADER_ROWS + 1):
            tier = row[ELIGIBLE_TIER]
            if tier not in TIER_RANK:
                continue

            pair = (row[LNCRNA_ID], row[EGENE_ID])
            stratum = (row[TISSUE], row[QTL_SOURCE])
            unit = (*pair, *stratum)
            axis = (*pair, row[MATCHED_CANCER])
            rho_sign = direction(row[SPEARMAN_RHO])
            if rho_sign == 0:
                raise ValueError(f"Missing or zero Spearman correlation in Table S5 row {row_number}")

            # Repeated records for a tissue and QTL source share one shuffled sign.
            if unit not in units:
                units[unit] = len(signs)
                signs.append(rho_sign)
                groups[stratum].append(units[unit])
            unit_index = units[unit]
            if signs[unit_index] != rho_sign:
                raise ValueError(f"Inconsistent correlation signs for permutation unit {unit!r}")

            # Assign the highest eligible tier before assessing direction consistency.
            tier_rank = TIER_RANK[tier]
            if axis not in axes:
                axes[axis] = len(highest_tiers)
                highest_tiers.append(tier_rank)
            axis_index = axes[axis]
            highest_tiers[axis_index] = min(highest_tiers[axis_index], tier_rank)

            observed_types, masks = record_consistency(row, rho_sign)
            reported_types = set(str(row[REPORTED_CONSISTENCY_TYPES] or "").strip(",").split(",")) - {""}
            if observed_types != reported_types:
                raise ValueError(
                    f"Table S5 row {row_number} reports {sorted(reported_types)}, "
                    f"but the reconstructed types are {sorted(observed_types)}"
                )
            if observed_types:
                consistent_axes.add(axis_index)
            if masks[1]:
                genetic_only_eligible.add(axis_index)
            if masks[3]:
                any_genetic_eligible.add(axis_index)

            edge = edges[unit_index, axis_index]
            for analysis, mask in enumerate(masks):
                edge[analysis] |= mask
    finally:
        workbook.close()

    axis_count = len(axes)
    eligible_counts = (
        axis_count,
        sum(tier < TIER_3_RANK for tier in highest_tiers),
        sum(tier == TIER_3_RANK for tier in highest_tiers),
        len(genetic_only_eligible),
        axis_count,
        len(any_genetic_eligible),
    )
    if (axis_count, len(consistent_axes)) != (899, 641):
        raise ValueError(
            f"Expected 899 eligible and 641 consistent axes in Table S5, "
            f"found {axis_count} eligible and {len(consistent_axes)} consistent"
        )
    return PermutationInput(
        signs, highest_tiers, list(groups.values()), edges, eligible_counts, len(consistent_axes)
    )


def run_permutations(data):
    compiler = os.environ.get("CXX") or "g++"
    with TemporaryDirectory() as directory:
        directory = Path(directory)
        input_path = directory / "permutation_input.txt"
        source_path = directory / "permutation.cpp"
        executable = directory / "permutation"

        # Keep the order of units, strata, and edges from the Table S5 records.
        with input_path.open("w", encoding="utf-8") as stream:
            print(
                len(data.signs),
                len(data.highest_tiers),
                len(data.groups),
                len(data.edges),
                PERMUTATIONS,
                SEED,
                file=stream,
            )
            print(*data.signs, file=stream)
            print(*data.highest_tiers, file=stream)
            for group in data.groups:
                print(len(group), *group, file=stream)
            for (unit, axis), masks in data.edges.items():
                print(unit, axis, *masks, file=stream)

        source_path.write_text(PERMUTATION_CPP, encoding="utf-8")
        subprocess.run(
            [compiler, "-std=c++11", "-O3", str(source_path), "-o", str(executable)],
            check=True,
        )
        with input_path.open(encoding="utf-8") as stream:
            output = subprocess.check_output([str(executable)], stdin=stream, text=True)

    observed_line, *histogram_lines = output.splitlines()
    observed = list(map(int, observed_line.split()))
    histogram = np.array([list(map(int, line.split())) for line in histogram_lines])
    if observed[0] != data.consistent_axes or observed[5] != 54:
        raise RuntimeError(f"Unexpected observed consistency counts: {observed}")
    if not np.all(histogram[:, 1:].sum(axis=0) == PERMUTATIONS):
        raise RuntimeError("The null distribution does not contain all permutations")
    return observed, histogram


def write_workbook(output_path, eligible_counts, observed, histogram):
    workbook = openpyxl.Workbook()
    summary = workbook.active
    summary.title = "Permutation results"
    summary.append([
        "Analysis", "Eligible axes", "Observed", "Observed rate", "Null mean",
        "Null SD", "Null 2.5%", "Null 97.5%", "O/E", "Upper-tail empirical P",
        "Permutations",
    ])

    axis_counts = histogram[:, 0]
    for index, (name, eligible, observed_count) in enumerate(
        zip(ANALYSIS_NAMES, eligible_counts, observed)
    ):
        frequencies = histogram[:, index + 1]
        null_mean = np.dot(axis_counts, frequencies) / PERMUTATIONS
        null_sd = np.sqrt(np.dot((axis_counts - null_mean) ** 2, frequencies) / PERMUTATIONS)
        lower, upper = np.searchsorted(
            np.cumsum(frequencies), [0.025 * PERMUTATIONS, 0.975 * PERMUTATIONS]
        )
        p_value = (1 + frequencies[observed_count:].sum()) / (PERMUTATIONS + 1)
        summary.append([
            name, eligible, observed_count, observed_count / eligible, null_mean,
            null_sd, int(lower), int(upper), observed_count / null_mean, p_value,
            PERMUTATIONS,
        ])
        print(name, eligible, observed_count, null_mean, p_value, flush=True)

    for row in summary.iter_rows(min_row=2):
        for column, number_format in ((3, "0.00%"), (4, "0.00"), (5, "0.00"), (8, "0.000"), (9, "0.000000")):
            row[column].number_format = number_format

    distribution = workbook.create_sheet("Permutation distribution")
    distribution.append(["Count", *ANALYSIS_NAMES])
    for row in histogram:
        if any(row[1:]):
            distribution.append([int(value) for value in row])

    for sheet in workbook:
        sheet.freeze_panes = "A2"
        sheet.auto_filter.ref = sheet.dimensions
        sheet.sheet_view.showGridLines = False
        for cell in sheet[1]:
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="23455F")
            cell.alignment = Alignment(vertical="center", wrap_text=True)
        sheet.row_dimensions[1].height = 32
        for column in sheet.columns:
            width = max(len(str(cell.value or "")) for cell in column) + 2
            sheet.column_dimensions[get_column_letter(column[0].column)].width = min(65, max(13, width))

    workbook.save(output_path)


def main():
    parser = argparse.ArgumentParser(
        description="Empirical assessment of direction consistency.",
        epilog="The permutation engine uses g++ by default. Set CXX to use another C++ compiler.",
    )
    parser.add_argument("table_s5", type=Path, help="Additional file 6 (Table S5) workbook")
    parser.add_argument("output", type=Path, help="Path for the output Excel workbook")
    args = parser.parse_args()

    data = read_permutation_input(args.table_s5)
    observed, histogram = run_permutations(data)
    print("observed", observed, flush=True)
    write_workbook(args.output, data.eligible_counts, observed, histogram)
    print(args.output)


if __name__ == "__main__":
    main()
