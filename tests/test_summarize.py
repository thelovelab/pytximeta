import numpy as np
import pandas as pd
import pytest

import pytximeta as tm


@pytest.fixture
def tx(coldata, linked_gtf, novel_ranges):
    adata = tm.import_data(coldata, quiet=True)
    return tm.update_metadata(adata, txp_data=novel_ranges, ranges=True)


def _naive(tx):
    """Reference implementation with pandas groupby, following tximport."""
    gene = tx.var["gene_id"].astype(str).to_numpy()
    cnt = pd.DataFrame(tx.X.T).groupby(gene).sum()
    ab = pd.DataFrame(tx.layers["abundance"].T).groupby(gene).sum()
    wl = pd.DataFrame(tx.layers["abundance"].T * tx.layers["length"].T).groupby(gene).sum()
    return cnt, ab, wl / ab


def test_summarize_matches_groupby(tx):
    g = tm.summarize_to_gene(tx)
    cnt, ab, ln = _naive(tx)
    assert list(g.var_names) == sorted(cnt.index)
    np.testing.assert_allclose(g.X, cnt.to_numpy().T)
    np.testing.assert_allclose(g.layers["abundance"], ab.to_numpy().T)
    ok = ~np.isnan(ln.to_numpy().T)
    np.testing.assert_allclose(g.layers["length"][ok], ln.to_numpy().T[ok])
    assert not np.isnan(g.layers["length"]).any()
    assert g.var.loc["ENSG01.1", "tx_ids"] == "ENST01.1,ENST02.1,ENST03.2"
    assert g.uns["tximeta"]["counts_from_abundance"] == "no"


def test_summarize_length_fallback(tx):
    g = tm.summarize_to_gene(tx)
    # ENSG03.1 has zero abundance in sample 0: geometric mean of other samples
    L = g.layers["length"][:, list(g.var_names).index("ENSG03.1")]
    np.testing.assert_allclose(L[0], np.exp(np.mean(np.log(L[1:]))))


def test_summarize_length_all_missing(tx):
    tx = tx.copy()
    j = list(tx.var_names).index("novel3")
    k = list(tx.var_names).index("novel4")
    for m in (tx.X, tx.layers["abundance"]):
        m[:, [j, k]] = 0
    g = tm.summarize_to_gene(tx)
    expect = tx.layers["length"][:, [j, k]].mean(axis=0).mean()
    np.testing.assert_allclose(g[:, "novel_gene2"].layers["length"].ravel(), expect)


@pytest.mark.parametrize("method", ["scaledTPM", "lengthScaledTPM"])
def test_counts_from_abundance(tx, method):
    g = tm.summarize_to_gene(tx, counts_from_abundance=method)
    g0 = tm.summarize_to_gene(tx)
    np.testing.assert_allclose(g.X.sum(axis=1), g0.X.sum(axis=1))
    expect = g0.layers["abundance"] * (g0.layers["length"].mean(axis=0) if method == "lengthScaledTPM" else 1)
    expect = expect * (g0.X.sum(axis=1) / expect.sum(axis=1))[:, None]
    np.testing.assert_allclose(g.X, expect)
    assert g.uns["tximeta"]["counts_from_abundance"] == method


def test_summarize_ranges(tx):
    g = tm.summarize_to_gene(tx)
    assert g.var.loc["ENSG01.1", ["seqnames", "start", "end", "strand"]].tolist() == ["chr1", 100, 600, "+"]
    assert g.var.loc["novel_gene2", ["start", "end", "strand"]].tolist() == [30, 45, "-"]
    ga = tm.summarize_to_gene(tx, assign_ranges="abundant")
    assert "isoform" in ga.var.columns
    iso = ga.var.loc["ENSG02.3", "isoform"]
    rng = tx.var.loc[iso, ["start", "end"]].tolist()
    assert ga.var.loc["ENSG02.3", ["start", "end"]].tolist() == rng


def test_summarize_tx2gene_and_missing(tx, caplog):
    t2g = pd.DataFrame({"tx": ["ENST01.1", "ENST02.1", "ENST04.1"], "gene": ["A", "A", "B"]})
    g = tm.summarize_to_gene(tx, tx2gene=t2g)
    assert list(g.var_names) == ["A", "B"]
    np.testing.assert_allclose(g[:, "A"].X.ravel(), tx[:, ["ENST01.1", "ENST02.1"]].X.sum(axis=1))
    with pytest.raises(ValueError, match="None of the transcripts"):
        tm.summarize_to_gene(tx, tx2gene=pd.DataFrame({"tx": ["zz"], "gene": ["A"]}))


def test_summarize_requires_gene_col(coldata):
    adata = tm.import_data(coldata, quiet=True)
    with pytest.raises(ValueError, match="update_metadata"):
        tm.summarize_to_gene(adata)


def test_summarize_h5ad(tx, tmp_path):
    g = tm.summarize_to_gene(tx)
    g.write_h5ad(tmp_path / "g.h5ad")


def test_pydeseq2_interop(tx):
    pydeseq2 = pytest.importorskip("pydeseq2")
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    g = tm.summarize_to_gene(tx)
    g.X = np.round(g.X)
    g.obs["condition"] = g.obs["condition"].astype("category")
    dds = DeseqDataSet(adata=g, design="~condition", quiet=True)
    dds.deseq2()
    ds = DeseqStats(dds, contrast=["condition", "B", "A"], quiet=True)
    ds.summary()
    assert set(ds.results_df.index) == set(g.var_names)
    # gene-level metadata carried through to the DeseqDataSet
    assert "tx_ids" in dds.var.columns
    del pydeseq2
