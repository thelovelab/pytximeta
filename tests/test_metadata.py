import json

import numpy as np
import pandas as pd
import pytest
from conftest import ANNOT, GENCODE48, NOVEL, NOVEL_TX

import pytximeta as tm


@pytest.fixture
def adata(coldata):
    return tm.import_data(coldata, quiet=True)


def test_hashtable():
    ht = tm.load_hashtable()
    assert list(ht.columns) == ["source", "organism", "release", "genome", "fasta", "gtf", "sha256"]
    assert {"GENCODE", "Ensembl", "RefSeq"} <= set(ht["source"])
    info = tm.get_txome_info(GENCODE48, quiet=True)
    assert info["source"] == "GENCODE" and info["release"] == "48"
    assert info["linked_txome"] is False and info["linked_txp_data"] is False
    assert tm.get_txome_info(NOVEL, quiet=True) is None


def test_inspect_digests_precomputed(adata):
    res = tm.inspect_digests(adata, full_digest=True)
    assert list(res["index"]) == ["annotated", "novel"]
    assert res.loc[0, "source"] == "GENCODE"
    assert res.loc[0, "organism"] == "Homo sapiens"
    assert res.loc[0, "release"] == "48"
    assert not res.loc[0, "linked_txome"]
    assert pd.isna(res.loc[1, "source"])
    assert list(res["small_digest"]) == [GENCODE48[:6], NOVEL[:6]]
    assert res.loc[0, "digest"] == GENCODE48
    # quant_info dict works too
    res2 = tm.inspect_digests(tm.get_quant_info(adata))
    assert res2.loc[0, "source"] == "GENCODE"
    with pytest.raises(ValueError):
        tm.inspect_digests(tm.get_quant_info(adata), count=True)
    with pytest.raises(ValueError):
        tm.inspect_digests(adata, prefer=["nope"])


def test_inspect_digests_linked(adata, linked_gtf, tmp_path):
    res = tm.inspect_digests(adata, count=True)
    assert res.loc[0, "source"] == "LocalGENCODE"
    assert res.loc[0, "linked_txome"]
    assert res.loc[0, "count"] == 8
    assert res.loc[1, "count"] == 0
    # prefer pre-computed first
    res = tm.inspect_digests(adata, prefer=["precomputed", "txome"])
    assert res.loc[0, "source"] == "GENCODE"
    # JSON written in tximeta's format (list of one record)
    rec = json.loads((tmp_path / "tiny_index.json").read_text())
    assert rec[0]["sha256"] == GENCODE48 and rec[0]["fasta"] == ["tiny.fa.gz"]


def test_linked_txome_registry_roundtrip(linked_gtf, tmp_path, cache_dir):
    # re-linking with the same info is a no-op; loading the JSON elsewhere restores it
    tbl = json.loads((cache_dir / "linkedTxomeTbl.json").read_text())
    assert len(tbl) == 1
    other = tmp_path / "cache2"
    tm.set_cache_dir(other)
    assert tm.get_txome_info(GENCODE48, prefer=["txome"], quiet=True) is None
    tm.load_linked_txome(tmp_path / "tiny_index.json")
    assert tm.get_txome_info(GENCODE48, prefer=["txome"], quiet=True)["index"] == "tiny_index"
    tm.set_cache_dir(None)


def test_update_metadata_annotated_only(adata, linked_gtf):
    out = tm.update_metadata(adata)
    assert out is not adata and adata.var.shape[1] == 0  # input untouched
    var = out.var
    assert list(var.columns) == ["tx_name", "tx_id", "gene_id", "index"]
    annot = [a[0] for a in ANNOT]
    assert (var.loc[annot, "index"] == "annotated").all()
    assert var.loc[NOVEL_TX, "index"].isna().all()
    assert var.loc[NOVEL_TX, "gene_id"].isna().all()
    # like R: tx_name is initialized from rownames
    assert list(var.loc[NOVEL_TX, "tx_name"]) == NOVEL_TX
    assert var.loc["ENST04.1", "gene_id"] == "ENSG02.3"
    assert out.uns["tximeta"]["txome_info"]["annotated"]["index"] == "tiny_index"


def test_update_metadata_with_ranges(adata, linked_gtf, novel_ranges, tmp_path):
    out = tm.update_metadata(adata, txp_data=novel_ranges, ranges=True)
    assert out.n_vars == 12
    var = out.var
    assert list(var.columns[:4]) == ["seqnames", "start", "end", "strand"]
    assert var.loc["ENST04.1", ["seqnames", "start", "end", "strand"]].tolist() == ["chr2", 1000, 3000, "-"]
    assert var.loc["novel3", ["seqnames", "start", "end", "strand"]].tolist() == ["chr5", 30, 35, "-"]
    assert (var.loc[NOVEL_TX, "index"] == "user").all()
    assert var.loc["novel1", "gene_id"] == "novel_gene1"
    assert var.loc["novel1", "type"] == "lncRNA"
    assert var.loc["ENST01.1", ["type"]].isna().all()
    np.testing.assert_array_equal(out.X, adata.X)
    out.write_h5ad(tmp_path / "ranged.h5ad")


def test_update_metadata_ranges_subset(adata, linked_gtf):
    # user data without ranges: ranges=True keeps only transcripts with ranges
    user = pd.DataFrame({"tx_name": ["novel1", "novel2"], "gene_id": ["g1", "g1"]})
    out = tm.update_metadata(adata, txp_data=user, ranges=True)
    assert out.n_vars == 8
    assert list(out.var_names) == [a[0] for a in ANNOT]
    out2 = tm.update_metadata(adata, txp_data=user)
    assert out2.var.loc["novel1", "index"] == "user"
    assert out2.var.loc["novel1", "gene_id"] == "g1"
    assert pd.isna(out2.var.loc["novel3", "index"])


def test_update_metadata_order(adata, linked_gtf):
    # user data overlapping annotated transcripts: later index in `order` wins
    user = pd.DataFrame({"tx_name": ["ENST01.1"], "gene_id": ["override"]})
    out = tm.update_metadata(adata, txp_data=user)
    assert out.var.loc["ENST01.1", "gene_id"] == "override"
    out = tm.update_metadata(adata, txp_data=user, order=["user", "annotated"])
    assert out.var.loc["ENST01.1", "gene_id"] == "ENSG01.1"
    assert out.var.loc["ENST01.1", "index"] == "annotated"


def test_linked_txp_data_for_novel(adata, linked_gtf, novel_ranges):
    tm.make_linked_txp_data(
        digest=NOVEL,
        index_name="my_novel",
        txp_data=novel_ranges,
        source="custom",
        organism="Homo sapiens",
        release="1",
        genome="GRCh38",
    )
    res = tm.inspect_digests(adata, count=True)
    assert res.loc[1, "linked_txp_data"]
    assert res.loc[1, "count"] == 4
    out = tm.update_metadata(adata, ranges=True)
    assert out.n_vars == 12
    assert (out.var.loc[NOVEL_TX, "index"] == "novel").all()
    assert out.var.loc["novel4", "end"] == 45


def test_make_linked_txp_data_requires_ranges(novel_ranges):
    with pytest.raises(ValueError, match="range columns"):
        tm.make_linked_txp_data(
            digest=NOVEL, index_name="x", txp_data=novel_ranges.drop(columns="strand"),
            source="s", organism="o", release="1", genome="g",
        )  # fmt: skip


def test_no_match_messages(adata):
    # no linked txome, and precomputed GENCODE would need network: prefer only txome
    out = tm.update_metadata(adata, prefer=["txome"])
    assert out.var.shape[1] == 0
