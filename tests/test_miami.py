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
