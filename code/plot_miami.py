#!/usr/bin/env python3

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd


CHROMOSOME_ORDER = list(range(1, 23)) + [23]
CHROMOSOME_LABELS = {23: "X"}
SIGNIFICANCE_P = 5e-8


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
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    cas = load_gwas(args.cas)
    ihd = load_gwas(args.ihd)

    plot_miami(cas, ihd, args.output_dir / f"{args.output_prefix}.png")
    plot_miami(
        cas,
        ihd,
        args.output_dir / f"{args.output_prefix}_chr19.png",
        chromosome=19,
    )


if __name__ == "__main__":
    main()
