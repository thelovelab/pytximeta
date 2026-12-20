"""Tests on tximportData's oarfish files (skipped if tximportData is not available).

Set TXIMPORTDATA to the package's inst/extdata directory to point elsewhere.
"""

import numpy as np
import pandas as pd
import pytest
from conftest import GENCODE48, TXIMPORTDATA

import pytximeta as tm

OARFISH = TXIMPORTDATA / "oarfish"
pytestmark = pytest.mark.skipif(not OARFISH.exists(), reason="tximportData not found")


@pytest.fixture(scope="module")
def real_coldata():
    names = [f"rep{i}" for i in (2, 3, 4)]
    files = [str(OARFISH / f"sgnex_h9_{n}.quant.gz") for n in names]
    return pd.DataFrame({"files": files, "names": names})


def test_real_import_and_inspect(real_coldata):
    adata = tm.import_data(real_coldata, quiet=True)
    assert adata.shape == (3, 423044)
    assert adata.var_names[0] == "ENST00000832824.1"
    assert adata.var_names[-1] == "novel11000"
    res = tm.inspect_digests(adata, full_digest=True)
    assert res.loc[0, "digest"] == GENCODE48
    assert res.loc[0, "source"] == "GENCODE" and res.loc[0, "release"] == "48"
    assert pd.isna(res.loc[1, "source"])


def _novel_example():
    """The synthetic novel transcripts from tximeta's updateMetadata() example."""
    n = 22 * 500
    start = np.tile(1_000_001 + np.arange(500) * 1000, 22)
    df = pd.DataFrame(
        {
            "seqnames": np.repeat([f"chr{c}" for c in range(1, 23)], 500),
            "start": start,
            "end": start + 999,
            "strand": "+",
            "tx_name": [f"novel{i}" for i in range(1, n + 1)],
            "gene_id": [f"novel_gene{g}" for g in np.repeat(np.arange(1, 221), 50)],
            "type": "protein_coding",
        }
    )
    return df.set_index("tx_name", drop=False)


@pytest.mark.network
def test_real_update_metadata_and_summarize(real_coldata, monkeypatch):
    """Downloads the GENCODE v48 GTF on first run (cached afterwards in the user cache)."""
    monkeypatch.delenv("PYTXIMETA_CACHE", raising=False)
    tm.set_cache_dir(None)
    adata = tm.import_data(real_coldata, quiet=True)
    res = tm.inspect_digests(adata, count=True)
    assert res.loc[0, "count"] == 385669
    out = tm.update_metadata(adata, txp_data=_novel_example(), ranges=True)
    assert out.n_vars == 385669 + 11000
    assert out.var["index"].value_counts().to_dict() == {"annotated": 385669, "user": 11000}
    g = tm.summarize_to_gene(out)
    np.testing.assert_allclose(g.X.sum(axis=1), out.X.sum(axis=1))
