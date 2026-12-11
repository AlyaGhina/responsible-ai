"""Nearest protein-coding gene for GWAS lead variants, from a GENCODE GTF.

GTF coordinates are 1-based and inclusive, the same convention as
base_pair_location in the GWAS files, so positions are compared directly.

See spec/spec.md ("Gene labels for lead variants") for the specification.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from miami import CHROM_CODES

GTF_COLUMNS = ["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"]

# Sequence names that are chromosomes: chr1..chr22, chrX, chrY, chrM.
_CHROM_NAME = r"^chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M)$"


def _attribute(attrs: pd.Series, key: str) -> pd.Series:
    return attrs.str.extract(rf'(?:^|;)\s*{key} "([^"]*)"', expand=False)


def load_protein_coding_genes(path: str | Path) -> pd.DataFrame:
    """Read protein-coding gene records from a GENCODE GTF (optionally gzipped).

    Returns a DataFrame with columns chrom (int code, chrX -> 23), start, end
    (1-based, inclusive), gene_name and gene_id, sorted by chrom and start.
    Records on sequences other than chr1-22, X, Y and M are dropped.
    """
    # Header lines start with "#". pandas' comment= would also cut data lines at
    # any later "#", so header lines are dropped by the chromosome filter instead.
    gtf = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=GTF_COLUMNS,
        usecols=["seqname", "feature", "start", "end", "attributes"],
        dtype=str,
        quoting=3,  # csv.QUOTE_NONE: attribute values contain double quotes
    )
    gtf = gtf[(gtf["feature"] == "gene") & gtf["seqname"].str.match(_CHROM_NAME, na=False)]
    gtf = gtf.astype({"start": np.int64, "end": np.int64})
    gtf = gtf[_attribute(gtf["attributes"], "gene_type") == "protein_coding"]

    name = gtf["seqname"].str.removeprefix("chr")
    genes = pd.DataFrame(
        {
            "chrom": name.map(lambda c: CHROM_CODES.get(c, c)).astype(int),
            "start": gtf["start"],
            "end": gtf["end"],
            "gene_name": _attribute(gtf["attributes"], "gene_name"),
            "gene_id": _attribute(gtf["attributes"], "gene_id"),
        }
    )
    # A record without gene_name falls back to its gene_id.
    genes["gene_name"] = genes["gene_name"].fillna(genes["gene_id"])
    return genes.sort_values(["chrom", "start", "gene_name"]).reset_index(drop=True)


NO_GENE = "no protein-coding gene"


def nearest_gene(genes: pd.DataFrame, chrom: int, pos: int) -> dict:
    """Nearest gene to a 1-based position on the same chromosome.

    Distance is 0 if the gene overlaps pos, otherwise the number of bases from
    pos to the nearer gene end. Ties are broken by gene start, then name;
    n_tied counts the genes at the minimal distance.
    """
    on_chrom = genes[genes["chrom"] == chrom]
    if on_chrom.empty:
        return {"gene_name": NO_GENE, "gene_id": None, "gene_start": None,
                "gene_end": None, "distance": None, "n_tied": 0}
    start = on_chrom["start"].to_numpy()
    end = on_chrom["end"].to_numpy()
    distance = np.maximum(0, np.maximum(start - pos, pos - end))
    best = distance.min()
    tied = on_chrom[distance == best].sort_values(["start", "gene_name"])
    gene = tied.iloc[0]
    return {
        "gene_name": gene["gene_name"],
        "gene_id": gene["gene_id"],
        "gene_start": int(gene["start"]),
        "gene_end": int(gene["end"]),
        "distance": int(best),
        "n_tied": len(tied),
    }


def annotate_leads(leads: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    """Add the nearest-gene columns to a table of lead variants (chrom, pos)."""
    found = [nearest_gene(genes, int(c), int(p)) for c, p in zip(leads["chrom"], leads["pos"])]
    extra = pd.DataFrame(found, index=leads.index,
                         columns=["gene_name", "gene_id", "gene_start", "gene_end", "distance", "n_tied"])
    return pd.concat([leads, extra], axis=1)


def gene_label(gene_name: str, distance: int | None) -> str:
    """Two-line label: gene name, then the distance if the gene doesn't overlap."""
    if distance is None or distance == 0:
        return gene_name
    kb = distance / 1000
    away = f"{kb:.0f} kb away" if kb >= 10 else f"{kb:.1f} kb away"
    return f"{gene_name}\n{away}"
