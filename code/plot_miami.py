#!/usr/bin/env python3

import argparse
import gzip
import re
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd


CHROMOSOME_ORDER = list(range(1, 23)) + [23]
CHROMOSOME_LABELS = {23: "X"}
SIGNIFICANCE_P = 5e-8
MAX_ANNOTATED_PEAKS = 6
MIN_PEAK_DISTANCE_BP = 1_000_000
GENE_NAME_PATTERN = re.compile(r'(?:^|;\s*)gene_name "([^"]+)"(?:;|$)')
GENE_TYPE_PATTERN = re.compile(r'(?:^|;\s*)gene_type "([^"]+)"(?:;|$)')


def chromosome_number(value: str) -> int | None:
    value = value.removeprefix("chr").upper()
    if value == "X":
        return 23
    try:
        return int(value)
    except ValueError:
        return None


def load_gwas(path: Path) -> pd.DataFrame:
    data = pd.read_csv(
        path,
        sep="\t",
        compression="gzip",
        usecols=["chromosome", "base_pair_location", "p_value"],
        dtype={"chromosome": str},
    )
    data["_input_order"] = data.index
    data["chromosome"] = data["chromosome"].map(chromosome_number)
    data["base_pair_location"] = pd.to_numeric(
        data["base_pair_location"], errors="coerce"
    )
    data["p_value"] = pd.to_numeric(data["p_value"], errors="coerce")

    data = data.dropna(
        subset=["chromosome", "base_pair_location", "p_value"]
    )
    data = data[
        data["p_value"].gt(0)
        & data["p_value"].le(1)
        & data["chromosome"].isin(CHROMOSOME_ORDER)
    ].copy()
    data["chromosome"] = data["chromosome"].astype(int)
    data["minus_log10_p"] = -np.log10(data["p_value"].to_numpy())
    return data


def load_protein_coding_genes(path: Path) -> dict[int, list[tuple[str, int, int]]]:
    genes: dict[int, list[tuple[str, int, int]]] = {}
    with gzip.open(path, "rt") as gtf:
        for line_number, line in enumerate(gtf, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Expected nine GTF columns at {path}:{line_number}")
            if fields[2] != "gene":
                continue

            gene_type = GENE_TYPE_PATTERN.search(fields[8])
            if gene_type is None or gene_type.group(1) != "protein_coding":
                continue
            gene_name = GENE_NAME_PATTERN.search(fields[8])
            if gene_name is None:
                raise ValueError(
                    f"Protein-coding gene has no gene_name at {path}:{line_number}"
                )
            chromosome = chromosome_number(fields[0])
            if chromosome not in CHROMOSOME_ORDER:
                continue
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError as error:
                raise ValueError(
                    f"Invalid GTF coordinates at {path}:{line_number}"
                ) from error
            if start < 1 or end < start:
                raise ValueError(
                    f"Invalid GTF interval at {path}:{line_number}: {start}-{end}"
                )
            genes.setdefault(chromosome, []).append(
                (gene_name.group(1), start, end)
            )
    return genes


def select_peaks(data: pd.DataFrame) -> pd.DataFrame:
    ranked = data.sort_values(
        ["p_value", "chromosome", "base_pair_location", "_input_order"],
        kind="mergesort",
    )
    selected: list[pd.Series] = []
    selected_positions: dict[int, list[float]] = {}
    for _, variant in ranked.iterrows():
        chromosome = int(variant["chromosome"])
        position = float(variant["base_pair_location"])
        if any(
            abs(position - previous_position) < MIN_PEAK_DISTANCE_BP
            for previous_position in selected_positions.get(chromosome, [])
        ):
            continue
        selected.append(variant)
        selected_positions.setdefault(chromosome, []).append(position)
        if len(selected) == MAX_ANNOTATED_PEAKS:
            break
    if not selected:
        return data.iloc[0:0].copy()
    return pd.DataFrame(selected)


def nearest_gene(
    chromosome: int,
    position: int,
    genes: dict[int, list[tuple[str, int, int]]],
) -> tuple[str, int]:
    chromosome_genes = genes.get(chromosome, [])
    if not chromosome_genes:
        raise ValueError(
            f"No protein-coding genes found for chromosome "
            f"{CHROMOSOME_LABELS.get(chromosome, chromosome)}"
        )

    gene_name, start, end = min(
        chromosome_genes,
        key=lambda gene: (
            max(gene[1] - position, position - gene[2], 0),
            gene[0],
            gene[1],
            gene[2],
        ),
    )
    distance = max(start - position, position - end, 0)
    return gene_name, distance


def chromosome_offsets(
    cas: pd.DataFrame, ihd: pd.DataFrame
) -> tuple[dict[int, int], dict[int, float]]:
    chromosome_data = pd.concat(
        [cas[["chromosome", "base_pair_location"]],
         ihd[["chromosome", "base_pair_location"]]],
        ignore_index=True,
    )
    maximums = chromosome_data.groupby("chromosome")[
        "base_pair_location"
    ].max()

    offsets = {}
    tick_centers = {}
    running_offset = 0
    for chromosome in CHROMOSOME_ORDER:
        if chromosome not in maximums.index:
            continue
        chromosome_length = int(maximums.loc[chromosome])
        tick_centers[chromosome] = running_offset + chromosome_length / 2
        offsets[chromosome] = running_offset
        running_offset += chromosome_length + 10_000_000

    return offsets, tick_centers


def add_panel_points(
    axis,
    data: pd.DataFrame,
    x_offsets: dict[int, int],
    sign: int,
    colors: tuple[str, str],
) -> None:
    for chromosome, chromosome_data in data.groupby("chromosome"):
        if chromosome not in x_offsets:
            continue
        x = (
            chromosome_data["base_pair_location"].to_numpy(dtype=float)
            + x_offsets[chromosome]
        )
        y = sign * chromosome_data["minus_log10_p"].to_numpy()
        axis.scatter(
            x,
            y,
            s=3,
            linewidths=0,
            color=colors[(chromosome - 1) % 2],
            rasterized=True,
        )


def add_peak_labels(
    axis,
    data: pd.DataFrame,
    genes: dict[int, list[tuple[str, int, int]]],
    x_offsets: dict[int, int],
    sign: int,
    color: str,
) -> None:
    peaks = select_peaks(data)
    peaks = peaks.sort_values(
        ["chromosome", "base_pair_location"], kind="mergesort"
    )
    horizontal_offsets = [0, -18, 18, -32, 32, -46]

    for index, (_, peak) in enumerate(peaks.iterrows()):
        chromosome = int(peak["chromosome"])
        position = int(peak["base_pair_location"])
        gene_name, _ = nearest_gene(chromosome, position, genes)
        x = position + x_offsets[chromosome]
        y = sign * peak["minus_log10_p"]
        horizontal_offset = horizontal_offsets[index]
        vertical_offset = 12 + (index % 3) * 18
        alignment = "right" if horizontal_offset < 0 else (
            "left" if horizontal_offset > 0 else "center"
        )

        axis.scatter(
            [x],
            [y],
            s=28,
            facecolor=color,
            edgecolor="white",
            linewidth=0.7,
            zorder=5,
        )
        axis.annotate(
            f"{gene_name}\n"
            f"chr{CHROMOSOME_LABELS.get(chromosome, chromosome)}:"
            f"{position:,}",
            xy=(x, y),
            xytext=(horizontal_offset, vertical_offset),
            textcoords="offset points",
            ha=alignment,
            va="bottom",
            fontsize=7.5,
            bbox={
                "boxstyle": "round,pad=0.25",
                "facecolor": "white",
                "edgecolor": color,
                "linewidth": 0.8,
                "alpha": 0.95,
            },
            arrowprops={"arrowstyle": "-", "color": color, "linewidth": 0.7},
            annotation_clip=False,
            zorder=6,
        )


def plot_miami(
    cas: pd.DataFrame,
    ihd: pd.DataFrame,
    output_path: Path,
    chromosome: int | None = None,
    genes: dict[int, list[tuple[str, int, int]]] | None = None,
) -> None:
    if chromosome is not None:
        cas = cas.loc[cas["chromosome"].eq(chromosome)].copy()
        ihd = ihd.loc[ihd["chromosome"].eq(chromosome)].copy()
        x_offsets = {chromosome: 0}
        tick_centers = {
            chromosome: (
                cas["base_pair_location"].max() / 2
                if not cas.empty
                else ihd["base_pair_location"].max() / 2
            )
        }
    else:
        x_offsets, tick_centers = chromosome_offsets(cas, ihd)

    fig, (top_axis, bottom_axis) = plt.subplots(
        2,
        1,
        figsize=(16, 8),
        sharex=True,
        gridspec_kw={"height_ratios": [1, 1], "hspace": 0.05},
    )

    add_panel_points(
        top_axis, cas, x_offsets, sign=1, colors=("#5875b6", "#a9b8d7")
    )
    add_panel_points(
        bottom_axis, ihd, x_offsets, sign=-1, colors=("#c55a5a", "#dba1a1")
    )
    if genes is not None:
        add_peak_labels(
            top_axis, cas, genes, x_offsets, sign=1, color="#294b8d"
        )
        add_peak_labels(
            bottom_axis, ihd, genes, x_offsets, sign=-1, color="#a52d2d"
        )

    cas_max = cas["minus_log10_p"].max() if not cas.empty else 0
    ihd_max = ihd["minus_log10_p"].max() if not ihd.empty else 0
    combined_max = max(cas_max, ihd_max)
    padding = 1.4 if genes is not None else 1.05
    y_limit = max(combined_max * padding, -np.log10(SIGNIFICANCE_P) * padding)
    significance_y = -np.log10(SIGNIFICANCE_P)

    top_axis.set_ylim(0, y_limit)
    bottom_axis.set_ylim(-y_limit, 0)
    top_axis.axhline(
        significance_y, color="black", linewidth=0.8, linestyle="--"
    )
    bottom_axis.axhline(
        -significance_y, color="black", linewidth=0.8, linestyle="--"
    )

    top_axis.set_ylabel(r"$-\log_{10}(p)$")
    bottom_axis.set_ylabel(r"$-\log_{10}(p)$")
    top_axis.set_title("CAS")
    bottom_axis.set_title("IHD", loc="right")

    bottom_axis.yaxis.set_major_formatter(
        FuncFormatter(lambda value, _: f"{abs(value):g}")
    )
    top_axis.grid(axis="y", alpha=0.2)
    bottom_axis.grid(axis="y", alpha=0.2)

    if chromosome is not None:
        cas_max_bp = cas["base_pair_location"].max() if not cas.empty else 0
        ihd_max_bp = ihd["base_pair_location"].max() if not ihd.empty else 0
        bottom_axis.set_xlim(
            0,
            max(cas_max_bp, ihd_max_bp) * 1.01,
        )
        bottom_axis.xaxis.set_major_formatter(
            FuncFormatter(lambda value, _: f"{value / 1_000_000:g}")
        )
        bottom_axis.set_xlabel("Base-pair position (Mb)")
        fig.suptitle(
            "Miami plot: CAS vs IHD (chromosome 19)", fontsize=14, y=0.98
        )
    else:
        bottom_axis.set_xticks(list(tick_centers.values()))
        bottom_axis.set_xticklabels(
            [
                CHROMOSOME_LABELS.get(chromosome, str(chromosome))
                for chromosome in tick_centers
            ]
        )
        bottom_axis.set_xlabel("Chromosome")
        fig.suptitle(
            "Miami plot: CAS (top) vs IHD (bottom)", fontsize=14, y=0.98
        )

    for axis in (top_axis, bottom_axis):
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def parse_args() -> argparse.Namespace:
    repository_root = Path(__file__).resolve().parent.parent
    subfolder = repository_root / "OBiWoW-2026-responsible-ai"

    parser = argparse.ArgumentParser(description="Create GWAS Miami plots")
    parser.add_argument(
        "--cas",
        type=Path,
        default=subfolder / "data/gwas/CAS.tsv.gz",
    )
    parser.add_argument(
        "--ihd",
        type=Path,
        default=subfolder / "data/gwas/IHD.tsv.gz",
    )
    parser.add_argument(
        "--genes",
        type=Path,
        help="GRCh38 GENCODE GTF; enables nearest protein-coding gene labels",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=repository_root / "task2",
    )
    parser.add_argument(
        "--output-prefix",
        default="miami_original",
        help="Filename prefix for the genome-wide and chromosome 19 plots",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    cas = load_gwas(args.cas)
    ihd = load_gwas(args.ihd)
    genes = load_protein_coding_genes(args.genes) if args.genes else None

    plot_miami(
        cas, ihd, args.output_dir / f"{args.output_prefix}.png", genes=genes
    )
    plot_miami(
        cas,
        ihd,
        args.output_dir / f"{args.output_prefix}_chr19.png",
        chromosome=19,
        genes=genes,
    )


if __name__ == "__main__":
    main()
