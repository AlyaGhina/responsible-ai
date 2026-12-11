"""Convert GWAS summary statistics between genome builds with UCSC liftOver.

Positions are converted with the `liftOver` program and a UCSC chain file.
Where a region maps to the opposite strand in the target build, alleles are
reverse-complemented so they still describe the forward-strand sequence.

Usage from the repository root:

    python code/liftover.py \
        --input OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz \
        --chain OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz \
        --out task2/CAS.GRCh38.tsv.gz

See spec/spec.md for the specification.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

CHROM, POS = "chromosome", "base_pair_location"
ALLELE_COLUMNS = ("effect_allele", "other_allele")
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(allele: str) -> str:
    """Reverse complement of a DNA allele ("A" -> "T", "AC" -> "GT")."""
    return allele.translate(_COMPLEMENT)[::-1]


@dataclass
class LiftoverResult:
    lifted: pd.DataFrame
    """Input rows that mapped, with chromosome/position in the target build."""
    unmapped: pd.DataFrame
    """Input rows that did not map, or mapped to a different chromosome."""
    n_flipped_strand: int
    """Number of lifted rows whose alleles were reverse-complemented."""

    def summary(self) -> str:
        n_in = len(self.lifted) + len(self.unmapped)
        return (
            f"{n_in} input rows: {len(self.lifted)} lifted, {len(self.unmapped)} dropped "
            f"({len(self.unmapped) / max(n_in, 1):.3%}); "
            f"{self.n_flipped_strand} alleles reverse-complemented (minus-strand mapping)"
        )


def _chrom_name(value) -> str:
    c = str(value).removeprefix("chr")
    return "chrX" if c == "23" else f"chr{c}"


def liftover_sumstats(
    df: pd.DataFrame, chain: str | Path, liftover_bin: str = "liftOver"
) -> LiftoverResult:
    """Lift `chromosome`/`base_pair_location` of a summary statistics table.

    Positions are 1-based. All other columns are kept unchanged, except the
    allele columns, which are reverse-complemented when the position maps to
    the minus strand. Rows that do not map, or map to a different chromosome
    (including alternative contigs), are returned in `unmapped`.
    """
    if shutil.which(liftover_bin) is None:
        raise FileNotFoundError(f"liftOver program not found: {liftover_bin}")

    df = df.reset_index(drop=True)
    bed = pd.DataFrame(
        {
            "chrom": df[CHROM].map(_chrom_name),
            "start": df[POS].astype("int64") - 1,  # BED is 0-based, half-open
            "end": df[POS].astype("int64"),
            "name": df.index.astype(str),  # row number, to join the result back
            "score": 0,
            "strand": "+",
        }
    )

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        bed.to_csv(tmp / "in.bed", sep="\t", header=False, index=False)
        subprocess.run(
            [liftover_bin, str(tmp / "in.bed"), str(chain), str(tmp / "out.bed"), str(tmp / "un.bed")],
            check=True,
            capture_output=True,
        )
        out = pd.read_csv(
            tmp / "out.bed",
            sep="\t",
            header=None,
            names=["chrom", "start", "end", "name", "score", "strand"],
            dtype={"chrom": str, "name": int},
        )

    out = out.set_index("name")
    same_chrom = out["chrom"] == bed.loc[out.index, "chrom"]
    single_base = (out["end"] - out["start"]) == 1
    out = out[same_chrom & single_base]

    lifted = df.loc[out.index].copy()
    lifted[POS] = out["end"].astype("int64")  # back to 1-based
    minus = (out["strand"] == "-").to_numpy()
    for col in ALLELE_COLUMNS:
        if col in lifted:
            lifted.loc[minus, col] = lifted.loc[minus, col].map(reverse_complement)

    unmapped = df.drop(index=out.index)
    return LiftoverResult(lifted.reset_index(drop=True), unmapped, int(minus.sum()))


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", required=True, help="Summary statistics TSV (may be gzipped)")
    parser.add_argument("--chain", required=True, help="UCSC chain file, e.g. hg19ToHg38.over.chain.gz")
    parser.add_argument("--out", required=True, help="Output TSV (.gz to compress)")
    parser.add_argument("--unmapped", help="Optional TSV for rows that could not be lifted")
    args = parser.parse_args(argv)

    result = liftover_sumstats(pd.read_csv(args.input, sep="\t"), args.chain)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    result.lifted.to_csv(args.out, sep="\t", index=False)
    if args.unmapped:
        result.unmapped.to_csv(args.unmapped, sep="\t", index=False)
    print(result.summary(), file=sys.stderr)


if __name__ == "__main__":
    main()
