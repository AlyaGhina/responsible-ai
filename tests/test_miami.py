import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

# The folder is named code/, which clashes with Python's standard "code"
# module, so import miami.py directly from that folder.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import miami  # noqa: E402


def write_tsv(path, rows):
    pd.DataFrame(rows, columns=["chromosome", "base_pair_location", "p_value", "extra"]).to_csv(
        path, sep="\t", index=False
    )
    return path


def test_chrom_to_int_handles_names():
    out = miami.chrom_to_int(pd.Series(["1", "chr2", "X", "x", 23, "MT"]))
    assert out.tolist() == [1, 2, 23, 23, 23, 26]


def test_chrom_label():
    assert miami.chrom_label(19) == "19"
    assert miami.chrom_label(23) == "X"


def test_load_sumstats_columns_and_mlog10p(tmp_path):
    path = write_tsv(tmp_path / "a.tsv", [[1, 100, 0.01, "a"], ["X", 200, 1e-8, "b"]])
    df = miami.load_sumstats(path)
    assert list(df.columns) == ["chrom", "pos", "p", "mlog10p"]
    assert df["chrom"].tolist() == [1, 23]
    np.testing.assert_allclose(df["mlog10p"], [2.0, 8.0])


def test_load_sumstats_drops_invalid_p(tmp_path):
    path = write_tsv(
        tmp_path / "a.tsv",
        [[1, 100, 0.5, ""], [1, 200, 0.0, ""], [1, 300, 1.5, ""], [1, 400, None, ""]],
    )
    assert miami.load_sumstats(path)["pos"].tolist() == [100]


def test_offsets_shared_between_inputs():
    a = pd.DataFrame({"chrom": [1, 2], "pos": [100, 50]})
    b = pd.DataFrame({"chrom": [1, 23], "pos": [300, 10]})
    off = miami.chrom_offsets(a, b)
    assert off.index.tolist() == [1, 2, 23]
    assert off["length"].tolist() == [300, 50, 10]
    assert off["offset"].tolist() == [0, 300, 350]
    x = miami.add_genome_x(b, off)["x"].tolist()
    assert x == [300, 360]


def _frame(chroms, ps):
    df = pd.DataFrame({"chrom": chroms, "pos": [1000 * (i + 1) for i in range(len(chroms))], "p": ps})
    df["mlog10p"] = -np.log10(df["p"])
    return df


def test_miami_plot_orientation():
    top = _frame([1, 2], [1e-3, 1e-10])
    bottom = _frame([1, 2], [1e-20, 1e-2])
    fig = miami.miami_plot(top, bottom, "T", "B")
    ax_top, ax_bot = fig.axes
    lo, hi = ax_top.get_ylim()
    assert lo == 0 and hi >= 20  # shared scale reaches the strongest signal
    assert ax_bot.get_ylim() == (hi, 0)  # bottom half inverted, same scale


def test_miami_plot_single_chrom_and_missing_chrom():
    top = _frame([1, 19], [1e-3, 1e-9])
    bottom = _frame([19, 19], [1e-4, 1e-6])
    fig = miami.miami_plot(top, bottom, "T", "B", chrom=19)
    assert "Chromosome 19" in fig.axes[1].get_xlabel()
    with pytest.raises(ValueError):
        miami.miami_plot(top, bottom, "T", "B", chrom=5)


def _leads_frame():
    # chrom 1: strongest at 10 Mb, a neighbour 0.5 Mb away, another exactly 1 Mb away
    return pd.DataFrame({
        "chrom": [1, 1, 1, 2, 2, 3],
        "pos": [10_000_000, 10_500_000, 11_000_000, 5_000_000, 5_000_100, 1_000],
        "p": [1e-30, 1e-25, 1e-20, 1e-10, 1e-10, 1e-3],
    }).assign(mlog10p=lambda d: -np.log10(d["p"]))


def test_select_leads_spacing_and_order():
    leads = miami.select_leads(_leads_frame(), n=6, min_distance=1_000_000)
    # 10.5 Mb is too close to 10 Mb; 11 Mb is exactly 1 Mb away and allowed;
    # on chrom 2 only one of two tied variants 100 bp apart is kept (lower position).
    assert list(zip(leads["chrom"], leads["pos"])) == [
        (1, 10_000_000), (1, 11_000_000), (2, 5_000_000), (3, 1_000)]
    assert leads["rank"].tolist() == [1, 2, 3, 4]


def test_select_leads_limit_and_threshold():
    assert len(miami.select_leads(_leads_frame(), n=2)) == 2
    assert miami.select_leads(_leads_frame(), max_p=5e-8)["chrom"].tolist() == [1, 1, 2]


def test_spread_labels_keeps_gap_and_bounds():
    x = miami.spread_labels(np.array([0.0, 0.1, 0.2, 9.9]), lo=0, hi=10, gap=1.0)
    assert np.all(np.diff(x) >= 1.0 - 1e-9)
    assert x.min() >= 0.5 and x.max() <= 9.5
    crowded = miami.spread_labels(np.zeros(20), lo=0, hi=10, gap=1.0)
    assert np.all(np.diff(crowded) > 0) and crowded.max() <= 10


def test_miami_plot_with_leads_labels_and_shared_scale():
    top = _leads_frame()
    bottom = _leads_frame().assign(p=lambda d: d["p"][::-1].to_numpy(),
                                   mlog10p=lambda d: -np.log10(d["p"]))
    tl = miami.select_leads(top).assign(gene_name="GENE_T", distance=0)
    bl = miami.select_leads(bottom).assign(gene_name="GENE_B", distance=12_000)
    fig = miami.miami_plot(top, bottom, "T", "B", top_leads=tl, bottom_leads=bl, note="note")
    ax_top, ax_bot = fig.axes
    lo, hi = ax_top.get_ylim()
    assert ax_bot.get_ylim() == (hi, lo)
    assert hi > 30 / (1 - miami.LABEL_BAND)  # headroom for labels above the highest point
    top_texts = [t.get_text() for t in ax_top.texts]
    assert top_texts.count("GENE_T") == len(tl)
    assert [t.get_text() for t in ax_bot.texts].count("GENE_B\n12 kb away") == len(bl)

    fig19 = miami.miami_plot(top, bottom, "T", "B", chrom=2, top_leads=tl, bottom_leads=bl)
    assert len(fig19.axes[0].texts) == 1  # only the chromosome-2 lead


def test_cli_writes_figure_and_lead_table(tmp_path):
    rows = [[1, 10_000_000, 1e-30, ""], [1, 10_200_000, 1e-12, ""], [2, 5_000, 1e-9, ""]]
    a = write_tsv(tmp_path / "a.tsv", rows)
    b = write_tsv(tmp_path / "b.tsv", rows)
    gtf = tmp_path / "g.gtf"
    attrs = 'gene_id "ENSG1"; gene_type "protein_coding"; gene_name "GENE1";'
    gtf.write_text("\t".join(["chr1", "X", "gene", "9999000", "10000500", ".", "+", ".", attrs]) + "\n")
    out, leads = tmp_path / "fig.png", tmp_path / "leads.tsv"
    miami.main(["--top", str(a), "--bottom", str(b), "--genes", str(gtf),
                "--out", str(out), "--leads-out", str(leads)])
    assert out.stat().st_size > 0
    table = pd.read_csv(leads, sep="\t")
    assert table["study"].tolist() == ["top", "top", "bottom", "bottom"]
    assert table["gene_name"].tolist() == ["GENE1", "no protein-coding gene"] * 2
    assert table["distance"].iloc[0] == 0
