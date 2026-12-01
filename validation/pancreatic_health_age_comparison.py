"""Compare pancreatic islet endocrine-cell proportions by disease status and age.

The script joins Anatomogram single-cell instances to dataset metadata and the
health-status mapping. Cell proportions are computed from the selected cell
annotation tool, using all cells annotated by that tool in each donor dataset
as the denominator.

Example:
  python validation/pancreatic_health_age_comparison.py \\
    --cell-instances anatomogram-data/anatomogram-sc-transcriptomics-cell-instances.csv.gz \\
    --metadata anatomogram-data/anatomogram-sc-transcriptomics-dataset-metadata.csv \\
    --health-status anatomogram-data/anatomogram-health-status-output.json \\
    --output-dir validation/pancreatic-comparison-output

Requires matplotlib. Default study and annotation tool reproduce the supplied
pancreatic plot (E-MTAB-5061, Azimuth).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from statistics import median
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})


STUDY_ID_DEFAULT = "E-MTAB-5061"
TOOL_DEFAULT = "azimuth"
CELL_TYPES = ("beta", "alpha", "gamma", "delta", "epsilon")
CELL_TITLES = {
    "beta": "β cells", "alpha": "α cells", "gamma": "γ (PP) cells",
    "delta": "δ cells", "epsilon": "ε cells",
}
PANEL_LIMITS = {
    "beta": (25, 5), "alpha": (80, 20), "gamma": (30, 5),
    "delta": (12, 3), "epsilon": (1.2, 0.2),
}
HEALTHY_LABEL = "healthy"
DISEASE_LABELS = {
    "healthy": "Healthy",
    "type ii diabetes mellitus": "Type 2 diabetes",
}
COLORS = {
    "healthy": "#237780",
    "type ii diabetes mellitus": "#c76236",
}
MARKERS = {"healthy": "o", "type ii diabetes mellitus": "^"}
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
    fields = ["dataset_id", "donor_id", "disease", "age_years", "n_cells"]
    fields += [column for cell_type in CELL_TYPES
               for column in (f"{cell_type}_count", f"{cell_type}_percent")]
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
        Line2D([0], [0], marker=MARKERS[group], linestyle="", markersize=7,
               markerfacecolor=COLORS[group], markeredgecolor="none",
               label=label)
        for group, label in DISEASE_LABELS.items()
    ]
    handles.append(Line2D([0], [0], marker="_", linestyle="", markersize=14,
                          markerfacecolor=DARK, markeredgecolor=DARK,
                          label="Group median"))
    return handles


def _style_axis(ax) -> None:
    ax.grid(axis="y", color=GRID, linewidth=0.75)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#aab8be")
    ax.spines["bottom"].set_color("#aab8be")
    ax.tick_params(colors=TEXT, labelsize=9, length=0, pad=6)


def _save_figure(fig, output: Path) -> None:
    """Save publication-friendly raster and vector versions from one figure."""
    output.parent.mkdir(parents=True, exist_ok=True)
    base = output.with_suffix("")
    fig.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_by_disease(rows: list[dict], output: Path, tool: str) -> None:
    fig = plt.figure(figsize=(10.5, 6.9))
    grid = fig.add_gridspec(2, 6, left=.075, right=.99, top=.81, bottom=.15,
                            wspace=.42, hspace=.55)
    slots = [(0, 0, 2), (0, 2, 4), (0, 4, 6), (1, 1, 3), (1, 3, 5)]
    axes = [fig.add_subplot(grid[row, start:end]) for row, start, end in slots]
    groups = ("healthy", "type ii diabetes mellitus")
    offsets = (-0.12, -0.06, 0.0, 0.06, 0.12)

    for panel_index, (ax, cell_type) in enumerate(zip(axes, CELL_TYPES)):
        for x, group in enumerate(groups):
            points = [row for row in rows if row["disease"] == group]
            values = [row[f"{cell_type}_percent"] for row in points]
            for point_index, (row, value) in enumerate(zip(points, values)):
                jitter = offsets[point_index % len(offsets)]
                ax.scatter(x + jitter, value, s=42, color=COLORS[group],
                           marker=MARKERS[group], edgecolors="white", linewidth=0.65, zorder=4)
            if values:
                ax.hlines(median(values), x - 0.19, x + 0.19, color=DARK,
                          linewidth=2.0, zorder=2)

        medians = {}
        for group in groups:
            values = [row[f"{cell_type}_percent"] for row in rows if row["disease"] == group]
            medians[group] = median(values)
        difference = medians[groups[1]] - medians[groups[0]]
        ax.text(0.5, 0.97, f"Median difference: {difference:+.1f} percentage points",
                transform=ax.transAxes, ha="center", va="top", fontsize=7.3, color=TEXT)
        ax.set_title(f"{chr(65 + panel_index)}  {CELL_TITLES[cell_type]}",
                     loc="left", fontsize=10, fontweight="bold", color=DARK, pad=7)
        ax.set_xlim(-0.4, 1.4)
        ymax, ystep = PANEL_LIMITS[cell_type]
        # Small negative padding keeps exact-zero observations clear of the bottom spine.
        ax.set_ylim(-0.06 * ymax, ymax)
        ax.set_yticks([i * ystep for i in range(round(ymax / ystep) + 1)])
        n_healthy = sum(row["disease"] == groups[0] for row in rows)
        n_diabetes = sum(row["disease"] == groups[1] for row in rows)
        ax.set_xticks([0, 1], [f"Healthy\n(n={n_healthy})", f"T2D\n(n={n_diabetes})"])
        if panel_index in (0, 3):
            ax.set_ylabel("Cells (% of donor pancreas annotations)", fontsize=9, color=TEXT)
        _style_axis(ax)

    fig.suptitle("Islet endocrine-cell annotations by disease status",
                 fontsize=14, fontweight="bold", color="#1d3039", x=0.075, ha="left", y=.97)
    fig.legend(handles=legend_handles(), loc="upper center", bbox_to_anchor=(0.52, .895),
               ncol=3, frameon=False, fontsize=8, handletextpad=0.5, columnspacing=1.2)
    fig.text(0.075, 0.035,
             f"Each point is one donor. Percentages use all unique {tool}-annotated cells in each full pancreas dataset; "
             "they are not within-islet proportions. "
             "Medians are descriptive; donor groups are small. Y-axis ranges differ by panel.",
             fontsize=7.5, color=TEXT, wrap=True)
    _save_figure(fig, output)


def plot_by_age(rows: list[dict], output: Path, tool: str) -> None:
    age_rows = [row for row in rows if row["age_years"] is not None]
    if not age_rows:
        raise ValueError("No matched donor records have numeric donor_age values.")

    fig = plt.figure(figsize=(10.5, 6.9))
    grid = fig.add_gridspec(2, 6, left=.075, right=.99, top=.81, bottom=.15,
                            wspace=.42, hspace=.55)
    slots = [(0, 0, 2), (0, 2, 4), (0, 4, 6), (1, 1, 3), (1, 3, 5)]
    axes = [fig.add_subplot(grid[row, start:end]) for row, start, end in slots]
    for panel_index, (ax, cell_type) in enumerate(zip(axes, CELL_TYPES)):
        for group in ("healthy", "type ii diabetes mellitus"):
            points = [row for row in age_rows if row["disease"] == group]
            ages = [row["age_years"] for row in points]
            values = [row[f"{cell_type}_percent"] for row in points]
            ax.scatter(ages, values, s=46, color=COLORS[group], marker=MARKERS[group],
                       edgecolors="white", linewidth=0.65,
                       zorder=3, label=DISEASE_LABELS[group])
        ax.set_title(f"{chr(65 + panel_index)}  {CELL_TITLES[cell_type]}",
                     loc="left", fontsize=10, fontweight="bold", color=DARK, pad=7)
        ax.set_xlim(18, 60)
        ax.set_xticks([20, 30, 40, 50, 60])
        ymax, ystep = PANEL_LIMITS[cell_type]
        # Keep zero-valued observations inside the plotting area rather than on the spine.
        ax.set_ylim(-0.06 * ymax, ymax)
        ax.set_yticks([i * ystep for i in range(round(ymax / ystep) + 1)])
        ax.set_xlabel("Donor age (years)", fontsize=9, color=TEXT)
        if panel_index in (0, 3):
            ax.set_ylabel("Cells (% of donor pancreas annotations)", fontsize=9, color=TEXT)
        _style_axis(ax)
    fig.suptitle("Islet endocrine-cell annotations across donor age",
                 fontsize=14, fontweight="bold", color="#1d3039", x=0.075, ha="left", y=.97)
    fig.legend(handles=legend_handles()[:2], loc="upper center", bbox_to_anchor=(0.52, .895),
               ncol=2, frameon=False, fontsize=8, handletextpad=0.5, columnspacing=1.2)
    fig.text(0.075, 0.035,
             f"Each point is one donor. Percentages use all unique {tool}-annotated cells in each full pancreas dataset; "
             "they are not within-islet proportions. Age and disease status are imbalanced; no trends are fitted.",
             fontsize=7.5, color=TEXT, wrap=True)
    _save_figure(fig, output)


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
