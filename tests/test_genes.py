import gzip
import sys
from pathlib import Path

import pandas as pd

# code/ clashes with Python's standard "code" module, so import from the folder.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import genes  # noqa: E402


def gtf_line(seq, feature, start, end, name, gene_type, gene_id=None):
    gene_id = gene_id or f"ENSG_{name}"
    attrs = f'gene_id "{gene_id}"; gene_type "{gene_type}"; gene_name "{name}"; level 2;'
    return "\t".join([seq, "HAVANA", feature, str(start), str(end), ".", "+", ".", attrs])


def write_gtf(path, lines):
    text = "##description: test\n" + "\n".join(lines) + "\n"
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


def test_load_keeps_protein_coding_genes_on_chromosomes(tmp_path):
    path = write_gtf(tmp_path / "g.gtf.gz", [
        gtf_line("chr1", "gene", 100, 200, "PC1", "protein_coding"),
        gtf_line("chr1", "gene", 300, 400, "LNC1", "lncRNA"),
        gtf_line("chr1", "transcript", 100, 200, "PC1", "protein_coding"),
        gtf_line("chrX", "gene", 500, 600, "PCX", "protein_coding"),
        gtf_line("KI270728.1", "gene", 1, 50, "SCAF", "protein_coding"),
        gtf_line("chr10", "gene", 7, 8, "PC10", "protein_coding") + ' note "a#b";',
    ])
    g = genes.load_protein_coding_genes(path)
    assert g["gene_name"].tolist() == ["PC1", "PC10", "PCX"]
    assert g["chrom"].tolist() == [1, 10, 23]
    assert g.loc[0, ["start", "end"]].tolist() == [100, 200]


def _genes():
    return pd.DataFrame({
        "chrom": [1, 1, 1, 2],
        "start": [1000, 1500, 5000, 1000],
        "end": [2000, 1800, 6000, 2000],
        "gene_name": ["B", "A", "C", "OTHER"],
        "gene_id": ["g1", "g2", "g3", "g4"],
    })


def test_overlap_and_boundaries_have_distance_zero():
    g = _genes()
    for pos in (1000, 1200, 2000):  # 1-based inclusive ends count as inside
        assert genes.nearest_gene(g, 1, pos)["distance"] == 0
    assert genes.nearest_gene(g, 1, 999)["distance"] == 1
    assert genes.nearest_gene(g, 1, 2001)["distance"] == 1


def test_nearest_on_either_side_and_same_chromosome_only():
    g = _genes()
    hit = genes.nearest_gene(g, 1, 4000)  # 2000 from B's end, 1000 from C's start
    assert (hit["gene_name"], hit["distance"]) == ("C", 1000)
    assert genes.nearest_gene(g, 2, 3000)["gene_name"] == "OTHER"


def test_tie_break_and_tie_count():
    g = _genes()
    hit = genes.nearest_gene(g, 1, 1600)  # inside both B (start 1000) and A (start 1500)
    assert hit["gene_name"] == "B" and hit["n_tied"] == 2


def test_no_gene_on_chromosome():
    hit = genes.nearest_gene(_genes(), 5, 100)
    assert hit["gene_name"] == genes.NO_GENE and hit["distance"] is None


def test_annotate_leads_and_label():
    leads = pd.DataFrame({"chrom": [1, 1], "pos": [1200, 4000]})
    out = genes.annotate_leads(leads, _genes())
    assert out["gene_name"].tolist() == ["B", "C"]
    assert genes.gene_label("B", 0) == "B"
    assert genes.gene_label("C", 1000) == "C\n1.0 kb away"
    assert genes.gene_label("C", 45_300) == "C\n45 kb away"
