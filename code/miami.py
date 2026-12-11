"""Miami plots of two sets of GWAS summary statistics.

A Miami plot shows two genome-wide association studies against each other:
-log10(p) of one study points up, the other points down, on a shared
genomic x-axis.

Usage from the repository root:

    python code/miami.py \
        --top OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz --top-label CAS \
        --bottom OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz --bottom-label IHD \
        --out task2/miami_original.png [--chrom 19]

Add --genes GENCODE.gtf.gz to label the strongest peaks of each study with
the nearest protein-coding gene (both inputs must then be on GRCh38).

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


def select_leads(
    df: pd.DataFrame,
    n: int = 6,
    min_distance: int = 1_000_000,
    max_p: float | None = None,
) -> pd.DataFrame:
    """Up to n variants with the lowest p-values, at least min_distance apart.

    Variants are taken in order of increasing p-value (ties: chromosome, then
    position). A variant is skipped if an already selected variant on the same
    chromosome is less than min_distance bp away. With max_p set, only
    variants with p < max_p are considered.
    """
    if max_p is not None:
        df = df[df["p"] < max_p]
    ordered = df.sort_values(["p", "chrom", "pos"], kind="mergesort")
    chosen: list = []
    taken: dict[int, list[int]] = {}
    for idx, chrom, pos in zip(ordered.index, ordered["chrom"], ordered["pos"]):
        if len(chosen) == n:
            break
        if any(abs(pos - q) < min_distance for q in taken.get(chrom, [])):
            continue
        chosen.append(idx)
        taken.setdefault(chrom, []).append(pos)
    leads = df.loc[chosen].copy()
    leads.insert(0, "rank", range(1, len(leads) + 1))
    return leads.reset_index(drop=True)


def spread_labels(x: np.ndarray, lo: float, hi: float, gap: float) -> np.ndarray:
    """Move sorted label positions x apart to at least gap, within [lo, hi].

    Each label stays as close to its own x as the spacing allows. If the labels
    don't fit, the gap shrinks to (hi - lo) / len(x).
    """
    x = np.asarray(x, dtype=float)
    if len(x) == 0:
        return x
    gap = min(gap, (hi - lo) / len(x))
    lo, hi = lo + gap / 2, hi - gap / 2
    out = np.clip(x, lo, hi)
    for i in range(1, len(out)):  # push right
        out[i] = max(out[i], out[i - 1] + gap)
    out[-1] = min(out[-1], hi)
    for i in range(len(out) - 2, -1, -1):  # pull back from the right edge
        out[i] = min(out[i], out[i + 1] - gap)
    out[0] = max(out[0], lo)
    for i in range(1, len(out)):  # restore spacing if the left edge pushed
        out[i] = max(out[i], out[i - 1] + gap)
    return out


# Fraction of a panel kept free for labels, at its outer edge.
LABEL_BAND = 0.25


def _draw_leads(ax, leads: pd.DataFrame, inverted: bool, xlim: tuple[float, float]) -> None:
    """Circle each lead variant and join it to a gene label in the label band."""
    from genes import gene_label  # code/genes.py

    if leads.empty:
        return
    leads = leads.sort_values("x")
    lo, hi = xlim
    label_x = spread_labels(leads["x"].to_numpy(), lo, hi, gap=0.09 * (hi - lo))
    ax.scatter(leads["x"], leads["mlog10p"], s=45, facecolors="none",
               edgecolors="black", linewidths=0.9, zorder=3)
    # Labels sit in the outer band: top of the upper panel, bottom of the
    # inverted lower panel (axes fraction 0 is the far end there).
    y_text, va = (1 - LABEL_BAND * 0.45, "bottom") if not inverted else (LABEL_BAND * 0.45, "top")
    for (_, lead), tx in zip(leads.iterrows(), label_x):
        ax.annotate(
            gene_label(lead["gene_name"], lead["distance"]),
            xy=(lead["x"], lead["mlog10p"]),
            xycoords="data",
            xytext=(tx, y_text),
            textcoords=("data", "axes fraction"),
            ha="center",
            va=va,
            fontsize=8,
            fontstyle="italic",
            linespacing=1.1,
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="0.6", linewidth=0.5),
            arrowprops=dict(arrowstyle="-", color="0.3", linewidth=0.6, shrinkA=0, shrinkB=4),
            zorder=4,
        )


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
    top_leads: pd.DataFrame | None = None,
    bottom_leads: pd.DataFrame | None = None,
    note: str | None = None,
    colors: tuple[str, str] = ("#1f4e79", "#7fa7d0"),
    point_size: float = 3.0,
    figsize: tuple[float, float] = (14, 7),
) -> plt.Figure:
    """Draw a Miami plot: `top` points up, `bottom` points down.

    With chrom=None all chromosomes are drawn on a shared genome-wide axis;
    with chrom set, only that chromosome is drawn with positions in Mb.
    Both halves share the same y-axis scale so heights are comparable.

    top_leads / bottom_leads are lead tables from select_leads() with the
    gene columns from genes.annotate_leads(); when given, the leads are circled
    and labelled with their gene, and extra headroom is added to both panels.
    note is printed under the plot.
    """
    labelled = top_leads is not None or bottom_leads is not None
    top_leads = top_leads if top_leads is not None else top.iloc[0:0].assign(gene_name="", distance=0)
    bottom_leads = (bottom_leads if bottom_leads is not None
                    else bottom.iloc[0:0].assign(gene_name="", distance=0))
    if chrom is not None:
        top = top[top["chrom"] == chrom].assign(x=lambda d: d["pos"] / 1e6)
        bottom = bottom[bottom["chrom"] == chrom].assign(x=lambda d: d["pos"] / 1e6)
        if top.empty and bottom.empty:
            raise ValueError(f"No variants on chromosome {chrom} in either input")
        top_leads = top_leads[top_leads["chrom"] == chrom].assign(x=lambda d: d["pos"] / 1e6)
        bottom_leads = bottom_leads[bottom_leads["chrom"] == chrom].assign(x=lambda d: d["pos"] / 1e6)
    else:
        offsets = chrom_offsets(top, bottom)
        top = add_genome_x(top, offsets)
        bottom = add_genome_x(bottom, offsets)
        top_leads = add_genome_x(top_leads, offsets)
        bottom_leads = add_genome_x(bottom_leads, offsets)

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, sharex=True, figsize=figsize, gridspec_kw={"hspace": 0.05}
    )
    _draw_half(ax_top, top, colors, point_size)
    _draw_half(ax_bot, bottom, colors, point_size)

    ymax = max(top["mlog10p"].max(), bottom["mlog10p"].max(), -np.log10(GENOME_WIDE_P)) * 1.05
    if labelled:  # same extra headroom in both panels keeps the scales equal
        ymax /= 1 - LABEL_BAND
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

    if labelled:
        xlim = ax_bot.get_xlim()
        _draw_leads(ax_top, top_leads, inverted=False, xlim=xlim)
        _draw_leads(ax_bot, bottom_leads, inverted=True, xlim=xlim)
    if note:
        ax_bot.annotate(note, xy=(0, 0), xycoords="axes fraction", xytext=(0, -38),
                        textcoords="offset points", ha="left", va="top", fontsize=7.5,
                        color="0.25", wrap=True)
    if title:
        fig.suptitle(title)
    return fig


LEAD_COLUMNS = ["study", "rank", "chrom", "pos", "p", "gene_name", "gene_id",
                "gene_start", "gene_end", "distance", "n_tied"]


def lead_note(n: int, min_distance: int, annotation: str, max_p: float | None) -> str:
    """Figure note that says how the labels were chosen."""
    threshold = f" with p < {max_p:g}" if max_p is not None else ""
    return (
        f"Circled: up to {n} variants per study with the lowest p-values{threshold}, at least "
        f"{min_distance / 1e6:g} Mb apart on the same chromosome. Label: nearest protein-coding gene "
        f"({annotation}; distance to the gene body, 0 if overlapping).\n"
        "The nearest gene is a locus pointer, not necessarily the gene that causes the association."
    )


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
    parser.add_argument("--genes", help="GENCODE GTF (GRCh38): label leads with the nearest "
                        "protein-coding gene")
    parser.add_argument("--n-leads", type=int, default=6, help="Leads per study (default 6)")
    parser.add_argument("--min-distance", type=int, default=1_000_000,
                        help="Minimum bp between leads on one chromosome (default 1000000)")
    parser.add_argument("--lead-max-p", type=float,
                        help="Only consider variants with p below this (default: no threshold)")
    parser.add_argument("--leads-out", help="Write the labelled leads to this TSV")
    args = parser.parse_args(argv)

    chrom = int(chrom_to_int(pd.Series([args.chrom]))[0]) if args.chrom else None
    top, bottom = load_sumstats(args.top), load_sumstats(args.bottom)
    top_leads = bottom_leads = note = None
    if args.genes:
        import genes  # code/genes.py; imported here to avoid a circular import

        gene_table = genes.load_protein_coding_genes(args.genes)
        top_leads, bottom_leads = (
            genes.annotate_leads(select_leads(df, args.n_leads, args.min_distance, args.lead_max_p),
                                 gene_table)
            for df in (top, bottom)
        )
        note = lead_note(args.n_leads, args.min_distance, Path(args.genes).name, args.lead_max_p)
        table = pd.concat([top_leads.assign(study=args.top_label),
                           bottom_leads.assign(study=args.bottom_label)])[LEAD_COLUMNS]
        print(table.to_string(index=False))
        if args.leads_out:
            Path(args.leads_out).parent.mkdir(parents=True, exist_ok=True)
            table.to_csv(args.leads_out, sep="\t", index=False)
    elif args.leads_out:
        parser.error("--leads-out needs --genes")

    fig = miami_plot(
        top,
        bottom,
        args.top_label,
        args.bottom_label,
        chrom=chrom,
        title=args.title,
        top_leads=top_leads,
        bottom_leads=bottom_leads,
        note=note,
    )
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
