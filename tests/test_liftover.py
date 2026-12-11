import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))  # code/ clashes with Python's built-in "code" module
import liftover  # noqa: E402

CHAIN = ROOT / "OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz"
needs_liftover = pytest.mark.skipif(
    shutil.which("liftOver") is None or not CHAIN.exists(), reason="liftOver or chain file missing"
)


def test_reverse_complement():
    assert liftover.reverse_complement("A") == "T"
    assert liftover.reverse_complement("G") == "C"
    assert liftover.reverse_complement("ACG") == "CGT"


@needs_liftover
def test_known_positions_and_strand():
    # Positions checked against dbSNP: rs429358 (APOE) and rs567840133, which
    # lies in a region that maps to the minus strand in GRCh38.
    df = pd.DataFrame(
        {
            "chromosome": [19, 21, 21],
            "variant_id": ["rs429358", "rs567840133", "nowhere"],
            "base_pair_location": [45411941, 10972500, 1],
            "effect_allele": ["C", "A", "A"],
            "other_allele": ["T", "G", "G"],
            "beta": [0.1, -0.36, 0.0],
        }
    )
    res = liftover.liftover_sumstats(df, CHAIN)

    lifted = res.lifted.set_index("variant_id")
    assert lifted.loc["rs429358", "base_pair_location"] == 44908684
    assert lifted.loc["rs429358", ["effect_allele", "other_allele"]].tolist() == ["C", "T"]
    assert lifted.loc["rs567840133", "base_pair_location"] == 10539957
    assert lifted.loc["rs567840133", ["effect_allele", "other_allele"]].tolist() == ["T", "C"]
    assert lifted.loc["rs567840133", "beta"] == -0.36  # effect estimates untouched
    assert res.unmapped["variant_id"].tolist() == ["nowhere"]
    assert res.n_flipped_strand == 1
