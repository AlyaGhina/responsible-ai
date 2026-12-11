"""Miami plots of two sets of GWAS summary statistics.

A Miami plot shows two genome-wide association studies against each other:
-log10(p) of one study points up, the other points down, on a shared
genomic x-axis.

Usage from the repository root:

    python code/miami.py \
        --top OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz --top-label CAS \
        --bottom OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz --bottom-label IHD \
        --out task2/miami_original.png [--chrom 19]

See spec/spec.md for the specification.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

GENOME_WIDE_P = 5e-8

# Non-numeric chromosome names mapped to the numeric codes used in the files.
CHROM_CODES = {"X": 23, "Y": 24, "XY": 25, "MT": 26, "M": 26}
CHROM_NAMES = {code: name for name, code in CHROM_CODES.items() if name != "M"}

COLUMNS = {"chromosome": "chrom", "base_pair_location": "pos", "p_value": "p"}


def chrom_to_int(values: pd.Series) -> pd.Series:
    """Convert chromosome names ("1", "chr1", "X", 23) to integer codes."""
    names = values.astype(str).str.upper().str.removeprefix("CHR")
    codes = names.map(lambda c: CHROM_CODES.get(c, c))
    return pd.to_numeric(codes, errors="raise").astype(int)


def chrom_label(code: int) -> str:
    """Integer chromosome code to display label (23 -> "X")."""
    return CHROM_NAMES.get(code, str(code))


def load_sumstats(path: str | Path) -> pd.DataFrame:
    """Read chromosome, position and p-value from a GWAS summary statistics TSV.

    Returns a DataFrame with columns chrom (int), pos (int), p (float) and
    mlog10p (float). Rows with a missing value or a p-value outside (0, 1]
    are dropped.
    """
    df = pd.read_csv(path, sep="\t", usecols=list(COLUMNS)).rename(columns=COLUMNS)
    df = df.dropna()
    df = df[(df["p"] > 0) & (df["p"] <= 1)].copy()
    df["chrom"] = chrom_to_int(df["chrom"])
    df["pos"] = df["pos"].astype(np.int64)
    df["mlog10p"] = -np.log10(df["p"])
    return df.reset_index(drop=True)


def chrom_offsets(*frames: pd.DataFrame) -> pd.DataFrame:
    """Start offset of each chromosome on a shared genome-wide x-axis.

    Chromosome lengths are taken as the largest position seen in any of the
    frames, so both halves of the plot use the same x coordinates.
    """
    lengths = pd.concat([f[["chrom", "pos"]] for f in frames]).groupby("chrom")["pos"].max()
    offsets = lengths.cumsum() - lengths
    return pd.DataFrame({"offset": offsets, "length": lengths})


def add_genome_x(df: pd.DataFrame, offsets: pd.DataFrame) -> pd.DataFrame:
    """Add column x: position on the genome-wide axis."""
    out = df.copy()
    out["x"] = out["pos"] + out["chrom"].map(offsets["offset"])
    return out


def _draw_half(ax, df: pd.DataFrame, colors: tuple[str, str], point_size: float) -> None:
    color = np.where(df["chrom"] % 2 == 1, colors[0], colors[1])
    ax.scatter(df["x"], df["mlog10p"], c=color, s=point_size, linewidths=0, rasterized=True)
    ax.axhline(-np.log10(GENOME_WIDE_P), color="red", linestyle="--", linewidth=0.8)


def miami_plot(
    top: pd.DataFrame,
    bottom: pd.DataFrame,
    top_label: str,
    bottom_label: str,
    chrom: int | None = None,
    title: str | None = None,
    colors: tuple[str, str] = ("#1f4e79", "#7fa7d0"),
    point_size: float = 3.0,
    figsize: tuple[float, float] = (14, 7),
) -> plt.Figure:
    """Draw a Miami plot: `top` points up, `bottom` points down.

    With chrom=None all chromosomes are drawn on a shared genome-wide axis;
    with chrom set, only that chromosome is drawn with positions in Mb.
    Both halves share the same y-axis scale so heights are comparable.
    """
    if chrom is not None:
        top = top[top["chrom"] == chrom].assign(x=lambda d: d["pos"] / 1e6)
        bottom = bottom[bottom["chrom"] == chrom].assign(x=lambda d: d["pos"] / 1e6)
        if top.empty and bottom.empty:
            raise ValueError(f"No variants on chromosome {chrom} in either input")
    else:
        offsets = chrom_offsets(top, bottom)
        top = add_genome_x(top, offsets)
        bottom = add_genome_x(bottom, offsets)

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, sharex=True, figsize=figsize, gridspec_kw={"hspace": 0.05}
    )
    _draw_half(ax_top, top, colors, point_size)
    _draw_half(ax_bot, bottom, colors, point_size)

    ymax = max(top["mlog10p"].max(), bottom["mlog10p"].max(), -np.log10(GENOME_WIDE_P)) * 1.05
    ax_top.set_ylim(0, ymax)
    ax_bot.set_ylim(ymax, 0)  # inverted: larger -log10(p) further down
    ax_top.set_ylabel(f"{top_label}\n$-\\log_{{10}}(p)$")
    ax_bot.set_ylabel(f"{bottom_label}\n$-\\log_{{10}}(p)$")

    for ax in (ax_top, ax_bot):
        ax.spines[["right"]].set_visible(False)
    ax_top.spines["bottom"].set_visible(False)
    ax_bot.spines["top"].set_visible(False)
    ax_top.tick_params(axis="x", bottom=False)

    if chrom is not None:
        ax_bot.set_xlabel(f"Chromosome {chrom_label(chrom)} position (Mb)")
    else:
        centers = offsets["offset"] + offsets["length"] / 2
        ax_bot.set_xticks(centers.to_numpy())
        ax_bot.set_xticklabels([chrom_label(c) for c in offsets.index], fontsize=8)
        ax_bot.set_xlabel("Chromosome")
        ax_bot.set_xlim(0, (offsets["offset"] + offsets["length"]).max())

    if title:
        fig.suptitle(title)
    return fig


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--top", required=True, help="Summary statistics for the upper half")
    parser.add_argument("--bottom", required=True, help="Summary statistics for the lower half")
    parser.add_argument("--top-label", default="top")
    parser.add_argument("--bottom-label", default="bottom")
    parser.add_argument("--chrom", help="Plot only this chromosome (e.g. 19 or X)")
    parser.add_argument("--title")
    parser.add_argument("--out", required=True, help="Output image path (e.g. .png)")
    parser.add_argument("--dpi", type=int, default=150)
    args = parser.parse_args(argv)

    chrom = int(chrom_to_int(pd.Series([args.chrom]))[0]) if args.chrom else None
    fig = miami_plot(
        load_sumstats(args.top),
        load_sumstats(args.bottom),
        args.top_label,
        args.bottom_label,
        chrom=chrom,
        title=args.title,
    )
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
