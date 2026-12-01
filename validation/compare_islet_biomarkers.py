#!/usr/bin/env python3
"""List and compare biomarkers reported in both healthy and T2D islet cells.

The input cell-summary JSON files contain donor-level summaries, including the
reported mean expression for listed biomarkers. Biomarkers are matched by
stable ID within cell type. A biomarker missing from a donor's top-listed set
is retained as missing, not converted to zero.

Example:
  python validation/compare_islet_biomarkers.py \\
    --healthy validation/cell-summaries-from-explorer/cell-summaries-healthy.json \\
    --diseased validation/cell-summaries-from-explorer/cell-summaries-diseased.json \\
    --donor-table anatomogram-data/anatomogram-sc-transcriptomics-dataset-metadata.csv \\
    --output-dir validation/islet-biomarker-output
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


PROJECT_ROOT = Path(__file__).resolve().parent.parent

DEFAULT_HEALTHY = (
    PROJECT_ROOT / "validation" / "cell-summaries-from-explorer"
    / "cell-summaries-healthy.json"
)
DEFAULT_DISEASED = (
    PROJECT_ROOT / "validation" / "cell-summaries-from-explorer"
    / "cell-summaries-diseased.json"
)
DEFAULT_DONOR_TABLE = (
    PROJECT_ROOT / "anatomogram-data"
    / "anatomogram-sc-transcriptomics-dataset-metadata.csv"
)
CELL_ORDER = ("alpha", "beta", "gamma", "delta", "epsilon")
CELL_TITLES = {
    "alpha": "α cells", "beta": "β cells", "gamma": "γ (PP) cells",
    "delta": "δ cells", "epsilon": "ε cells",
}
GROUPS = ("Healthy", "Type 2 diabetes")
COLORS = {"Healthy": "#237780", "Type 2 diabetes": "#C76236"}
MARKERS = {"Healthy": "o", "Type 2 diabetes": "^"}
INK = "#19343A"
MUTED = "#52666B"
GRID = "#D9E1E2"


def parse_donor(cell_source: str) -> str:
    """Extract donor token from a summary's source URL."""
    match = re.search(r"#ANATOMOGRAM-[^#]*?-(H\d+|T2D\d+)#", cell_source, re.I)
    if match:
        return match.group(1).upper()
    parts = cell_source.split("#")
    if len(parts) > 1:
        token = parts[1].rsplit("-", 1)[-1]
        if token:
            return token
    raise ValueError(f"Could not parse donor from cell_source: {cell_source}")


def load_donor_ages(path: Path | None) -> dict[tuple[str, str], str]:
    if path is None or not path.exists():
        return {}

    ages: dict[tuple[str, str], str] = {}

    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            dataset_id = row.get("dataset_id", "")
            if "E-MTAB-5061" not in dataset_id:
                continue

            donor = row.get("id", "").strip().rsplit("-", 1)[-1].upper()
            age = row.get("donor_age", "").strip()

            if donor.startswith("T2D"):
                condition = "type 2 diabetes"
            elif donor.startswith("H"):
                condition = "healthy"
            else:
                continue

            if donor and age:
                ages[(donor, condition)] = age

    return ages


def _biomarker_fields(summary: dict) -> list[tuple[str, str, str, float]]:
    """Return (type, stable ID, label, expression) records from one cell row."""
    found = []
    type_keys = (
        ("genes", "gene"),
        ("proteins", "protein"),
        ("lipids", "lipid"),
    )
    for array_key, biomarker_type in type_keys:
        for item in summary.get(array_key, []) or []:
            biomarker_id = (
                item.get("gene_id") or item.get("protein_id") or
                item.get("lipid_id") or item.get("id") or item.get("ensemble_id") or
                item.get("gene_label") or item.get("protein_label") or item.get("lipid_label")
            )
            label = (
                item.get("gene_label") or item.get("protein_label") or
                item.get("lipid_label") or item.get("label") or str(biomarker_id)
            )
            raw_value = item.get("mean_expression", item.get("expression"))
            if biomarker_id is None or raw_value is None:
                continue
            try:
                value = float(raw_value)
            except (TypeError, ValueError):
                continue
            if not math.isfinite(value):
                continue
            found.append((biomarker_type, str(biomarker_id), str(label), value))
    return found


def load_condition(path: Path, condition: str) -> list[dict]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    rows = []
    for record in payload:
        donor = parse_donor(record.get("cell_source", ""))
        for summary in record.get("summary", []):
            cell_type = str(summary.get("cell_label", "")).strip().lower()
            for biomarker_type, biomarker_id, label, value in _biomarker_fields(summary):
                rows.append({
                    "condition": condition,
                    "donor": donor,
                    "cell_type": cell_type,
                    "biomarker_type": biomarker_type,
                    "biomarker_id": biomarker_id,
                    "biomarker": label,
                    "mean_expression": value,
                })
    if not rows:
        raise ValueError(f"No biomarker expression records found in {path}")
    return rows


def select_shared(records: list[dict]) -> tuple[list[dict], list[dict]]:
    identities: dict[tuple[str, str], dict[str, set[str]]] = defaultdict(
        lambda: {GROUPS[0]: set(), GROUPS[1]: set()}
    )
    for row in records:
        key = (row["cell_type"], row["biomarker_type"])
        identities[key][row["condition"]].add(row["biomarker_id"])

    shared_rows = []
    for (cell_type, biomarker_type), by_group in identities.items():
        shared_ids = by_group[GROUPS[0]] & by_group[GROUPS[1]]
        for biomarker_id in shared_ids:
            match = next(r for r in records if r["cell_type"] == cell_type
                         and r["biomarker_type"] == biomarker_type
                         and r["biomarker_id"] == biomarker_id)
            shared_rows.append({
                "cell_type": cell_type,
                "biomarker_type": biomarker_type,
                "biomarker_id": biomarker_id,
                "biomarker": match["biomarker"],
            })
    shared_rows.sort(key=lambda r: (
        CELL_ORDER.index(r["cell_type"]) if r["cell_type"] in CELL_ORDER else 99,
        r["biomarker_type"], r["biomarker"].casefold(), r["biomarker_id"],
    ))
    keys = {(r["cell_type"], r["biomarker_type"], r["biomarker_id"])
            for r in shared_rows}
    selected = [r for r in records if
                (r["cell_type"], r["biomarker_type"], r["biomarker_id"]) in keys]
    return shared_rows, selected


def build_comparison(shared: list[dict], records: list[dict], ages: dict) -> list[dict]:
    lookup = defaultdict(list)
    for row in records:
        key = (row["cell_type"], row["biomarker_type"], row["biomarker_id"], row["condition"])
        lookup[key].append(row)

    output = []
    for item in shared:
        result = dict(item)
        values_by_group = {}
        donors_by_group = {}
        for group in GROUPS:
            vals = lookup[(item["cell_type"], item["biomarker_type"], item["biomarker_id"], group)]
            vals = sorted(vals, key=lambda r: r["donor"])
            values_by_group[group] = [r["mean_expression"] for r in vals]
            donors_by_group[group] = vals
            prefix = "healthy" if group == GROUPS[0] else "diseased"
            result[f"{prefix}_n"] = len(vals)
            result[f"{prefix}_median"] = median(values_by_group[group]) if vals else ""
            result[f"{prefix}_donor_values"] = "; ".join(
                f"{r['donor']}={r['mean_expression']:.6g}" for r in vals
            )
            result[f"{prefix}_donor_ages"] = "; ".join(
                f"{r['donor']}={ages.get((r['donor'], group.lower()), 'NA')}"
                for r in vals
            )
        hmed, dmed = result["healthy_median"], result["diseased_median"]
        result["median_difference_diseased_minus_healthy"] = dmed - hmed if hmed != "" and dmed != "" else ""
        result["log2_ratio_diseased_over_healthy"] = (
            math.log2(dmed / hmed) if hmed and dmed and hmed > 0 and dmed > 0 else ""
        )
        output.append(result)
    return output


def write_csv(rows: list[dict], path: Path, columns: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def make_plot(shared: list[dict], donor_rows: list[dict], comparison: list[dict], output: Path) -> None:
    by_cell = defaultdict(list)
    for row in comparison:
        by_cell[row["cell_type"]].append(row)
    present_cells = [ct for ct in CELL_ORDER if by_cell.get(ct)]
    if not present_cells:
        raise ValueError("No cell type has biomarkers shared across both conditions")

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })
    ncols = 2 if len(present_cells) > 1 else 1
    nrows = math.ceil(len(present_cells) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(13.2, max(6.4, 3.2 * nrows)), squeeze=False)
    axes_flat = list(axes.flat)
    obs = defaultdict(list)
    for row in donor_rows:
        key = (row["cell_type"], row["biomarker_type"], row["biomarker_id"], row["condition"])
        obs[key].append(row)

    all_positive = [r["mean_expression"] for r in donor_rows if r["mean_expression"] > 0]
    if not all_positive:
        raise ValueError("No positive expression values are available for logarithmic plotting")
    min_expr = 10 ** math.floor(math.log10(min(all_positive)))
    max_expr = 10 ** math.ceil(math.log10(max(all_positive)))
    if min_expr == max_expr:
        min_expr /= 10
        max_expr *= 10

    for panel_i, cell_type in enumerate(present_cells):
        ax = axes_flat[panel_i]
        rows = by_cell[cell_type]
        # Order genes by the larger condition median to place strong signals near the top.
        rows.sort(key=lambda r: max(r["healthy_median"], r["diseased_median"]), reverse=True)
        labels = []
        for y, item in enumerate(rows):
            key_base = (cell_type, item["biomarker_type"], item["biomarker_id"])
            h = obs[(*key_base, GROUPS[0])]
            d = obs[(*key_base, GROUPS[1])]
            labels.append(f"{item['biomarker']}  ({len(h)}/{len(d)})")
            for group, donors, offset in ((GROUPS[0], h, -0.14), (GROUPS[1], d, 0.14)):
                if not donors:
                    continue
                donor_y = [y + offset + (i - (len(donors) - 1) / 2) * 0.035
                           for i in range(len(donors))]
                ax.scatter([r["mean_expression"] for r in donors], donor_y,
                           s=22, marker=MARKERS[group], color=COLORS[group],
                           alpha=.55, edgecolors="white", linewidth=.35, zorder=3)
                med = median(r["mean_expression"] for r in donors)
                ax.scatter([med], [y + offset], s=54, marker="D",
                           color=COLORS[group], edgecolors="white", linewidth=.6,
                           zorder=4)
            if h and d:
                ax.plot([item["healthy_median"], item["diseased_median"]], [y, y],
                        color=GRID, linewidth=1.4, zorder=1)

        ax.set_yticks(range(len(rows)), labels)
        ax.invert_yaxis()
        ax.set_xscale("log")
        ax.set_xlim(min_expr * .7, max_expr * 1.4)
        ax.grid(axis="x", color=GRID, linewidth=.7)
        ax.set_axisbelow(True)
        ax.set_title(f"{chr(65 + panel_i)}  {CELL_TITLES.get(cell_type, cell_type)}",
                     loc="left", fontweight="bold", color=INK, pad=7)
        ax.tick_params(axis="y", length=0, labelsize=7.3, pad=5, colors=INK)
        ax.tick_params(axis="x", labelsize=7.5, colors=MUTED)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.set_xlabel("Reported mean expression (log scale)", color=MUTED, labelpad=5)
        ax.text(.99, 1.01, "label: n donors (healthy/T2D)", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=6.8, color=MUTED)

    for ax in axes_flat[len(present_cells):]:
        ax.remove()
    handles = [
        Line2D([], [], marker="o", linestyle="", color=COLORS[GROUPS[0]],
               markersize=6, label="Healthy donor"),
        Line2D([], [], marker="^", linestyle="", color=COLORS[GROUPS[1]],
               markersize=6, label="Type 2 diabetes donor"),
        Line2D([], [], marker="D", linestyle="", color=INK,
               markersize=5, label="Group median"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .985),
               ncol=3, frameon=False, fontsize=8)
    fig.suptitle(
    "Biomarker expression across pancreatic islet cell types "
    "in healthy and type 2 diabetes donors",
    x=.06, y=1.035, ha="left", fontsize=13,
    fontweight="bold", color=INK,
    )
    fig.text(.06, .015,
             "Biomarkers are matched by stable ID within cell type. Points show donor-level reported mean expression; diamonds show medians among donors listing the biomarker. Unlisted values are missing, not zero. Donor age is available in the accompanying CSV; groups are small and age-imbalanced, so comparisons are descriptive.",
             ha="left", va="bottom", fontsize=7.2, color=MUTED, wrap=True)
    fig.tight_layout(rect=(.04, .075, .99, .94), h_pad=1.5, w_pad=1.5)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output.with_suffix(".png"), dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(output.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(output.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def run(healthy: Path, diseased: Path, donor_table: Path | None, output_dir: Path) -> None:
    records = load_condition(healthy, GROUPS[0]) + load_condition(diseased, GROUPS[1])
    shared, shared_records = select_shared(records)
    if not shared:
        raise ValueError("No shared biomarkers found between the condition files")
    ages = load_donor_ages(donor_table)
    comparison = build_comparison(shared, shared_records, ages)

    output_dir.mkdir(parents=True, exist_ok=True)
    shared_path = output_dir / "islet_biomarkers_by_cell_type.csv"
    comparison_path = output_dir / "islet_biomarker_comparison.csv"
    donor_path = output_dir / "islet_biomarker_donor_values.csv"
    write_csv(shared, shared_path,
              ["cell_type", "biomarker_type", "biomarker_id", "biomarker"])
    comparison_columns = [
        "cell_type", "biomarker_type", "biomarker_id", "biomarker",
        "healthy_n", "healthy_median", "healthy_donor_values", "healthy_donor_ages",
        "diseased_n", "diseased_median", "diseased_donor_values", "diseased_donor_ages",
        "median_difference_diseased_minus_healthy", "log2_ratio_diseased_over_healthy",
    ]
    write_csv(comparison, comparison_path, comparison_columns)
    donor_output = []
    for row in shared_records:
        donor_output.append({**row, "age_years": ages.get((row["donor"], row["condition"].lower()), "")})
    donor_columns = ["cell_type", "biomarker_type", "biomarker_id", "biomarker",
                     "condition", "donor", "age_years", "mean_expression"]
    write_csv(donor_output, donor_path, donor_columns)
    make_plot(shared, shared_records, comparison, output_dir / "islet_biomarker_comparison")

    print("Shared biomarkers by cell type (matched on stable biomarker ID):")
    by_cell = defaultdict(list)
    for row in shared:
        by_cell[row["cell_type"]].append(row)
    for cell_type in CELL_ORDER:
        items = by_cell.get(cell_type, [])
        if items:
            print(f"\n{CELL_TITLES.get(cell_type, cell_type)} ({len(items)}):")
            for row in items:
                print(f"  {row['biomarker']} [{row['biomarker_id']}]")
    print("\nOutputs:")
    for path in (shared_path, comparison_path, donor_path,
                 output_dir / "islet_biomarker_comparison.png",
                 output_dir / "islet_biomarker_comparison.pdf",
                 output_dir / "islet_biomarker_comparison.svg"):
        print(path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--healthy", type=Path, default=DEFAULT_HEALTHY)
    parser.add_argument("--diseased", type=Path, default=DEFAULT_DISEASED)
    parser.add_argument("--donor-table", type=Path, default=DEFAULT_DONOR_TABLE)
    parser.add_argument("--output-dir", type=Path, default=PROJECT_ROOT / "islet_biomarker_output")
    args = parser.parse_args()
    donor_table = args.donor_table if args.donor_table and args.donor_table.exists() else None
    run(args.healthy, args.diseased, donor_table, args.output_dir)


if __name__ == "__main__":
    main()