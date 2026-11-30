"""Compare pancreatic cell-type proportions by donor disease status and age.

The script joins Anatomogram single-cell instances to dataset metadata and the
health-status mapping. Cell proportions are computed from the selected cell
annotation tool, using all cells annotated by that tool in each donor dataset
as the denominator.

Example:
  python validation/pancreatic_health_age_comparison.py \\
    --cell-instances anatomogram-data/anatomogram-sc-transcriptomics-cell-instances.csv.gz \\
    --metadata anatomogram-data/anatomogram-sc-transcriptomics-dataset-metadata.csv \\
    --health-status anatomogram-data/anatomogram-health-status-output.json \\
    --output-dir validation/pancreatic_comparison_output

Requires matplotlib. Default study and annotation tool reproduce the supplied
pancreatic plot (E-MTAB-5061, Azimuth).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


STUDY_ID_DEFAULT = "E-MTAB-5061"
TOOL_DEFAULT = "azimuth"
CELL_TYPES = ("beta", "alpha", "acinar")
HEALTHY_LABEL = "healthy"
DISEASE_LABELS = {
    "healthy": "Healthy",
    "type ii diabetes mellitus": "Type II diabetes",
}
COLORS = {
    "healthy": "#237780",
    "type ii diabetes mellitus": "#c76236",
}
DARK = "#202a2e"
TEXT = "#36474f"
GRID = "#d9e1e5"


def read_health_status(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8") as stream:
        records = json.load(stream)
    return {
        row["dataset_id"]: row["donor_disease"].strip().lower()
        for row in records
    }


def read_donor_metadata(path: Path, study_id: str) -> dict[str, dict]:
    metadata = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if study_id not in row.get("dataset_id", ""):
                continue
            raw_age = row.get("donor_age", "").strip()
            try:
                age = float(raw_age) if raw_age else None
            except ValueError:
                age = None
            metadata[row["dataset_id"]] = {
                "donor_id": row.get("id", "").rsplit("-", 1)[-1],
                "age_years": age,
                "organ": row.get("organ", ""),
            }
    return metadata


def collect_donor_proportions(
    instances_path: Path,
    metadata_path: Path,
    health_path: Path,
    study_id: str,
    tool: str,
) -> list[dict]:
    health = read_health_status(health_path)
    metadata = read_donor_metadata(metadata_path, study_id)

    # Keep unique cell IDs for denominators and numerators so duplicate rows
    # in an input file cannot inflate the proportions.
    cells_by_dataset: dict[str, set[str]] = defaultdict(set)
    target_cells: dict[tuple[str, str], set[str]] = defaultdict(set)
    with gzip.open(instances_path, "rt", encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            dataset = row.get("dataset", "")
            if study_id not in dataset or row.get("tool", "").lower() != tool.lower():
                continue
            cell = row.get("cell", "")
            if not cell:
                continue
            cells_by_dataset[dataset].add(cell)
            cell_type = row.get("cell_label", "").strip().lower()
            if cell_type in CELL_TYPES:
                target_cells[(dataset, cell_type)].add(cell)

    donor_rows = []
    for dataset, cells in cells_by_dataset.items():
        disease = health.get(dataset)
        donor = metadata.get(dataset)
        if disease not in DISEASE_LABELS or donor is None or not cells:
            continue
        denominator = len(cells)
        result = {
            "dataset_id": dataset,
            "donor_id": donor["donor_id"],
            "disease": disease,
            "age_years": donor["age_years"],
            "n_cells": denominator,
        }
        for cell_type in CELL_TYPES:
            count = len(target_cells[(dataset, cell_type)])
            result[f"{cell_type}_count"] = count
            result[f"{cell_type}_percent"] = 100 * count / denominator
        donor_rows.append(result)

    donor_rows.sort(key=lambda row: (row["disease"], row["age_years"] or float("inf"), row["donor_id"]))
    if not donor_rows:
        raise ValueError(
            "No donors matched across the three files. Check the study ID, tool, "
            "and that the input files refer to the same dataset release."
        )
    return donor_rows


def save_donor_table(rows: list[dict], path: Path) -> None:
    fields = [
        "dataset_id", "donor_id", "disease", "age_years", "n_cells",
        "beta_count", "beta_percent", "alpha_count", "alpha_percent",
        "acinar_count", "acinar_percent",
    ]
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def save_age_ranges(rows: list[dict], path: Path) -> None:
    groups = defaultdict(list)
    for row in rows:
        if row["age_years"] is not None:
            groups[row["disease"]].append(row)
    with path.open("w", encoding="utf-8", newline="") as stream:
        fields = ["disease", "donor_count_with_age", "min_age_years", "max_age_years", "donor_ages_years"]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for disease in sorted(groups):
            donors = groups[disease]
            ages = [row["age_years"] for row in donors]
            ages_text = "; ".join(f"{row['donor_id']}={row['age_years']:g}" for row in donors)
            writer.writerow({
                "disease": DISEASE_LABELS[disease],
                "donor_count_with_age": len(donors),
                "min_age_years": min(ages),
                "max_age_years": max(ages),
                "donor_ages_years": ages_text,
            })


def legend_handles() -> list[Line2D]:
    handles = [
        Line2D([0], [0], marker="o", linestyle="", markersize=7,
               markerfacecolor=COLORS[group], markeredgecolor="none",
               label=label)
        for group, label in DISEASE_LABELS.items()
    ]
    handles.append(Line2D([0], [0], marker="D", linestyle="", markersize=7,
                          markerfacecolor=DARK, markeredgecolor="none",
                          label="Group mean"))
    return handles


def plot_by_disease(rows: list[dict], output: Path, tool: str) -> None:
    panel_config = {
        "beta": ("A  Islet of Langerhans  |  beta", (0, 25), range(0, 26, 5)),
        "alpha": ("B  Islet of Langerhans  |  alpha", (0, 80), range(0, 81, 20)),
        "acinar": ("C  Pancreatic acinus  |  acinar", (-1.5, 45), range(0, 41, 10)),
    }
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 6.5))
    groups = ("healthy", "type ii diabetes mellitus")

    for ax, cell_type in zip(axes, CELL_TYPES):
        title, ylim, yticks = panel_config[cell_type]
        for x, group in enumerate(groups):
            points = [row for row in rows if row["disease"] == group]
            values = [row[f"{cell_type}_percent"] for row in points]
            if values:
                # Keep all donors centered on their disease group, as in the
                # supplied reference figure. Each marker remains one donor.
                x_positions = [x] * len(values)
                ax.scatter(x_positions, values, s=48, color=COLORS[group],
                           edgecolors="none", zorder=3)
                ax.scatter(x, sum(values) / len(values), marker="D", s=82,
                           color=DARK, edgecolors="none", zorder=4)
                for row, value, point_x in zip(points, values, x_positions):
                    if (cell_type == "beta" and row["donor_id"].upper() == "T2D4") or (
                        cell_type == "acinar" and row["donor_id"].upper() == "H3"
                    ):
                        ax.annotate(row["donor_id"], (point_x, value), xytext=(6, 7),
                                    textcoords="offset points", fontsize=10,
                                    fontweight="bold", color="#333333")
        ax.set_title(title, loc="left", fontsize=13, fontweight="bold", color=DARK, pad=14)
        ax.set_xlim(-0.45, 1.45)
        ax.set_ylim(*ylim)
        ax.set_yticks(list(yticks))
        ax.set_xticks([0, 1], ["Healthy", "Type II diabetes"])
        ax.set_ylabel("Cells in donor dataset (%)", fontsize=11, color=TEXT)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#aab8be")
        ax.spines["bottom"].set_color("#aab8be")
        ax.tick_params(colors=TEXT, labelsize=10, length=0, pad=7)

    fig.suptitle("Pancreatic FTU-associated cell types across EBI donors",
                 fontsize=18, fontweight="bold", color="#1d3039", y=0.98)
    fig.legend(handles=legend_handles(), loc="upper center", bbox_to_anchor=(0.5, 0.91),
               ncol=3, frameon=False, fontsize=11, handletextpad=0.6, columnspacing=1.8)
    fig.text(0.105, 0.055,
             "Each point is one donor. Percentages use all cells in that donor's pancreas dataset as the denominator.",
             fontsize=10.5, color=TEXT)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.77, bottom=0.19, wspace=0.31)
    fig.savefig(output, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_by_age(rows: list[dict], output: Path, tool: str) -> None:
    age_rows = [row for row in rows if row["age_years"] is not None]
    if not age_rows:
        raise ValueError("No matched donor records have numeric donor_age values.")

    fig, axes = plt.subplots(1, 3, figsize=(15.2, 6.5))
    for ax, cell_type in zip(axes, CELL_TYPES):
        title = {"beta": "A  Beta", "alpha": "B  Alpha", "acinar": "C  Acinar"}[cell_type]
        max_count = max(row[f"{cell_type}_count"] for row in age_rows)
        for group in ("healthy", "type ii diabetes mellitus"):
            points = [row for row in age_rows if row["disease"] == group]
            ages = [row["age_years"] for row in points]
            values = [row[f"{cell_type}_count"] for row in points]
            ax.scatter(ages, values, s=55, color=COLORS[group], edgecolors="none",
                       zorder=3, label=DISEASE_LABELS[group])
            for row, age, value in zip(points, ages, values):
                ax.annotate(row["donor_id"], (age, value), xytext=(5, 5),
                            textcoords="offset points", fontsize=8,
                            color=TEXT)
        ax.set_title(title, loc="left", fontsize=13, fontweight="bold", color=DARK, pad=14)
        ax.set_ylim(0, max_count * 1.18 if max_count else 1)
        ax.set_xlabel("Donor age (years)", fontsize=11, color=TEXT)
        ax.set_ylabel("Annotated cell count", fontsize=11, color=TEXT)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#aab8be")
        ax.spines["bottom"].set_color("#aab8be")
        ax.tick_params(colors=TEXT, labelsize=10, length=0, pad=7)
    fig.suptitle("Pancreatic cell-type counts by donor age",
                 fontsize=18, fontweight="bold", color="#1d3039", y=0.98)
    fig.legend(handles=legend_handles()[:2], loc="upper center", bbox_to_anchor=(0.5, 0.91),
               ncol=2, frameon=False, fontsize=11, handletextpad=0.6, columnspacing=1.8)
    fig.text(0.105, 0.055,
             f"Each point is one donor. Counts are raw {tool} annotations; dataset totals vary by donor.",
             fontsize=10.5, color=TEXT)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.77, bottom=0.19, wspace=0.31)
    fig.savefig(output, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell-instances", required=True, type=Path,
                        help="Gzipped Anatomogram cell-instances CSV")
    parser.add_argument("--metadata", required=True, type=Path,
                        help="Anatomogram dataset metadata CSV containing donor_age")
    parser.add_argument("--health-status", required=True, type=Path,
                        help="JSON mapping dataset_id to donor_disease")
    parser.add_argument("--study-id", default=STUDY_ID_DEFAULT,
                        help=f"Study identifier to compare (default: {STUDY_ID_DEFAULT})")
    parser.add_argument("--tool", default=TOOL_DEFAULT,
                        help=f"Cell annotation tool (default: {TOOL_DEFAULT})")
    parser.add_argument("--output-dir", type=Path, default=Path("pancreatic_comparison_output"))
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    donors = collect_donor_proportions(
        args.cell_instances, args.metadata, args.health_status, args.study_id, args.tool
    )
    donor_csv = args.output_dir / "pancreatic_donor_celltype_percentages.csv"
    age_csv = args.output_dir / "pancreatic_donor_age_ranges.csv"
    disease_png = args.output_dir / "pancreatic_celltypes_by_health_status.png"
    age_png = args.output_dir / "pancreatic_celltypes_by_age.png"
    save_donor_table(donors, donor_csv)
    save_age_ranges(donors, age_csv)
    plot_by_disease(donors, disease_png, args.tool)
    plot_by_age(donors, age_png, args.tool)

    print(f"Donors included: {len(donors)}")
    for disease in ("healthy", "type ii diabetes mellitus"):
        aged = [r["age_years"] for r in donors if r["disease"] == disease and r["age_years"] is not None]
        if aged:
            print(f"{DISEASE_LABELS[disease]} donor ages: {min(aged):g}-{max(aged):g} years (n={len(aged)})")
    print(f"Saved {disease_png}")
    print(f"Saved {age_png}")
    print(f"Saved {donor_csv}")
    print(f"Saved {age_csv}")


if __name__ == "__main__":
    main()
