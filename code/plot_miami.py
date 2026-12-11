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
MAX_GENE_LABELS = 6
MIN_PEAK_SEPARATION = 1_000_000
GENE_NAME_PATTERN = re.compile(r'(?:^|;)\s*gene_name "([^"]+)"')
GENE_TYPE_PATTERN = re.compile(r'(?:^|;)\s*gene_type "([^"]+)"')


def load_gwas(path: Path) -> pd.DataFrame:
    data = pd.read_csv(
        path,
        sep="\t",
        compression="gzip",
        usecols=["chromosome", "base_pair_location", "p_value"],
        dtype={"chromosome": str},
    )
    data["chromosome"] = pd.to_numeric(data["chromosome"], errors="coerce")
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


def chromosome_number(name: str) -> int | None:
    label = name.removeprefix("chr")
    if label == "X":
        return 23
    if label.isdecimal() and int(label) in CHROMOSOME_ORDER:
        return int(label)
    return None


def load_protein_coding_genes(path: Path) -> dict[int, list[tuple[int, int, str]]]:
    genes: dict[int, list[tuple[int, int, str]]] = {}
    with gzip.open(path, "rt") as gtf:
        for line_number, line in enumerate(gtf, start=1):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Expected nine GTF columns on line {line_number}")
            if fields[2] != "gene":
                continue

            gene_type = GENE_TYPE_PATTERN.search(fields[8])
            if gene_type is None or gene_type.group(1) != "protein_coding":
                continue
            gene_name = GENE_NAME_PATTERN.search(fields[8])
            if gene_name is None:
                raise ValueError(f"Missing gene_name on GTF line {line_number}")

            chromosome = chromosome_number(fields[0])
            if chromosome is None:
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError as error:
                raise ValueError(
                    f"Invalid gene coordinates on GTF line {line_number}"
                ) from error
            if start < 1 or end < start:
                raise ValueError(f"Invalid gene interval on GTF line {line_number}")
            genes.setdefault(chromosome, []).append(
                (start, end, gene_name.group(1))
            )

    for chromosome_genes in genes.values():
        chromosome_genes.sort(key=lambda gene: (gene[0], gene[1], gene[2]))
    return genes


def select_and_annotate_peaks(
    data: pd.DataFrame,
    genes_by_chromosome: dict[int, list[tuple[int, int, str]]],
) -> list[dict[str, int | float | str]]:
    ranked = data.sort_values(
        ["p_value", "chromosome", "base_pair_location"], kind="stable"
    )
    selected: list[dict[str, int | float | str]] = []

    for variant in ranked.itertuples(index=False):
        chromosome = int(variant.chromosome)
        position = int(variant.base_pair_location)
        if any(
            peak["chromosome"] == chromosome
            and abs(peak["position"] - position) < MIN_PEAK_SEPARATION
            for peak in selected
        ):
            continue

        chromosome_genes = genes_by_chromosome.get(chromosome, [])
        if not chromosome_genes:
            raise ValueError(
                f"No protein-coding genes found for chromosome {chromosome}"
            )

        def distance(gene: tuple[int, int, str]) -> int:
            start, end, _ = gene
            if position < start:
                return start - position
            if position > end:
                return position - end
            return 0

        nearest_gene = min(
            chromosome_genes,
            key=lambda gene: (distance(gene), gene[2], gene[0]),
        )
        selected.append(
            {
                "chromosome": chromosome,
                "position": position,
                "minus_log10_p": float(variant.minus_log10_p),
                "gene_name": nearest_gene[2],
            }
        )
        if len(selected) == MAX_GENE_LABELS:
            break

    return selected


def add_gene_labels(
    axis,
    peaks: list[dict[str, int | float | str]],
    x_offsets: dict[int, int],
    sign: int,
) -> None:
    visible_peaks = sorted(
        (peak for peak in peaks if peak["chromosome"] in x_offsets),
        key=lambda peak: (peak["chromosome"], peak["position"]),
    )
    for index, peak in enumerate(visible_peaks):
        chromosome = int(peak["chromosome"])
        position = int(peak["position"])
        x = position + x_offsets[chromosome]
        y = sign * float(peak["minus_log10_p"])
        if sign > 0:
            lane = 0.97 - index * 0.13
            vertical_alignment = "top"
            color = "#344f83"
        else:
            lane = 0.03 + index * 0.13
            vertical_alignment = "bottom"
            color = "#a74343"
        chromosome_label = CHROMOSOME_LABELS.get(chromosome, str(chromosome))
        axis.annotate(
            f"{peak['gene_name']}\nchr{chromosome_label}:{position:,}",
            xy=(x, y),
            xycoords="data",
            xytext=(x, lane),
            textcoords=axis.get_xaxis_transform(),
            ha="center",
            va=vertical_alignment,
            fontsize=7,
            color="black",
            bbox={
                "boxstyle": "round,pad=0.25",
                "facecolor": "white",
                "edgecolor": color,
                "linewidth": 0.7,
                "alpha": 0.94,
            },
            arrowprops={"arrowstyle": "-", "color": color, "linewidth": 0.8},
            annotation_clip=False,
            zorder=5,
        )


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


def plot_miami(
    cas: pd.DataFrame,
    ihd: pd.DataFrame,
    output_path: Path,
    chromosome: int | None = None,
    gene_labels: dict[str, list[dict[str, int | float | str]]] | None = None,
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

    cas_max = cas["minus_log10_p"].max() if not cas.empty else 0
    ihd_max = ihd["minus_log10_p"].max() if not ihd.empty else 0
    combined_max = max(cas_max, ihd_max)
    y_limit = max(combined_max * 1.05, -np.log10(SIGNIFICANCE_P) * 1.05)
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

    if gene_labels is not None:
        add_gene_labels(top_axis, gene_labels["CAS"], x_offsets, sign=1)
        add_gene_labels(bottom_axis, gene_labels["IHD"], x_offsets, sign=-1)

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
        "--output-dir",
        type=Path,
        default=repository_root / "task2",
    )
    parser.add_argument(
        "--output-prefix",
        default="miami_original",
        help="Filename prefix for the genome-wide and chromosome 19 plots",
    )
    parser.add_argument(
        "--gene-annotations",
        type=Path,
        help="GENCODE GTF used to select and label nearby protein-coding genes",
    )
    parser.add_argument(
        "--genomewide-only",
        action="store_true",
        help="Create only the genome-wide plot",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    cas = load_gwas(args.cas)
    ihd = load_gwas(args.ihd)
    gene_labels = None
    if args.gene_annotations is not None:
        genes = load_protein_coding_genes(args.gene_annotations)
        gene_labels = {
            "CAS": select_and_annotate_peaks(cas, genes),
            "IHD": select_and_annotate_peaks(ihd, genes),
        }

    plot_miami(
        cas,
        ihd,
        args.output_dir / f"{args.output_prefix}.png",
        gene_labels=gene_labels,
    )
    if not args.genomewide_only:
        plot_miami(
            cas,
            ihd,
            args.output_dir / f"{args.output_prefix}_chr19.png",
            chromosome=19,
            gene_labels=gene_labels,
        )


if __name__ == "__main__":
    main()
