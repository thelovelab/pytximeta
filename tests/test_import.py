import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from conftest import GENCODE48, NOVEL, _meta

import pytximeta as tm


def test_import_data_oarfish(coldata, oarfish_dir, tmp_path):
    adata = tm.import_data(coldata, quiet=True)
    assert adata.shape == (3, 12)
    assert list(adata.obs_names) == ["s1", "s2", "s3"]
    assert list(adata.obs.columns) == ["condition"]
    # characters after the bar are stripped, versions kept
    assert adata.var_names[0] == "ENST01.1"
    assert adata.var_names[-1] == "novel4"
    assert {k for k in adata.layers if k is not None} == {"abundance", "length"}
    # oarfish: abundance is num_reads, as in R tximport
    np.testing.assert_array_equal(adata.X, adata.layers["abundance"])

    _, files = oarfish_dir
    raw = pd.read_csv(files[1], sep="\t")
    np.testing.assert_array_equal(adata.X[1], raw["num_reads"].to_numpy())
    np.testing.assert_array_equal(adata.layers["length"][1], raw["len"].to_numpy())

    tx = adata.uns["tximeta"]
    assert tx["tximeta_info"]["type"] == "oarfish"
    assert tx["counts_from_abundance"] == "no"
    qi = tm.get_quant_info(adata)
    assert len(qi["digest"]) == 3
    assert qi["digest"][0]["annotated_transcripts_digest"]["sha256_digests"]["sha256_seqs"] == GENCODE48

    # h5ad round trip
    path = tmp_path / "x.h5ad"
    adata.write_h5ad(path)
    back = ad.read_h5ad(path)
    assert tm.get_quant_info(back) == qi


def test_import_data_messages(coldata, caplog):
    import logging

    logger = logging.getLogger("pytximeta")
    logger.addHandler(caplog.handler)
    try:
        tm.import_data(coldata)
    finally:
        logger.removeHandler(caplog.handler)
    assert "inspect_digests()" in caplog.text


def test_import_data_mismatched_index(coldata, oarfish_dir):
    d, _ = oarfish_dir
    (d / "sample2.meta_info.json").write_text(json.dumps(_meta(annot="a" * 64)))
    with pytest.raises(ValueError, match="do not share the same index"):
        tm.import_data(coldata, quiet=True)


def test_import_data_requires_novel(coldata, oarfish_dir):
    d, _ = oarfish_dir
    for s in range(3):
        (d / f"sample{s}.meta_info.json").write_text(json.dumps(_meta(with_novel=False)))
    with pytest.raises(ValueError, match="mixed `annotated` and `novel`"):
        tm.import_data(coldata, quiet=True)


def test_import_data_missing_meta(coldata, oarfish_dir):
    d, _ = oarfish_dir
    (d / "sample0.meta_info.json").unlink()
    with pytest.raises(FileNotFoundError, match="metadata files are missing"):
        tm.import_data(coldata, quiet=True)


def test_import_data_bad_args(coldata):
    with pytest.raises(ValueError, match="mixed_digest"):
        tm.import_data(coldata, type="salmon")
    with pytest.raises(ValueError, match="supports"):
        tm.import_data(coldata, type="kallisto")
    with pytest.raises(ValueError, match="'files' and 'names'"):
        tm.import_data(coldata.drop(columns="names"))


def test_import_data_salmon_mixed_digest(tmp_path, rng):
    names = ["ENST01.1", "ENST02.1", "novel1"]
    files = []
    for s in range(2):
        d = tmp_path / f"salmon{s}"
        (d / "aux_info").mkdir(parents=True)
        quant = pd.DataFrame(
            {
                "Name": names,
                "Length": [500, 600, 700],
                "EffectiveLength": [350.5, 450.5, 550.5],
                "TPM": [10.0, 20.0, 30.0],
                "NumReads": rng.integers(0, 100, 3).astype(float),
            }
        )
        quant.to_csv(d / "quant.sf", sep="\t", index=False)
        (d / "aux_info" / "meta_info.json").write_text(json.dumps({"index_seq_hash": "abc", "index_name_hash": "def"}))
        (d / "mixed_ref_digests.json").write_text(json.dumps(_meta()["digest"]))
        files.append(str(d / "quant.sf"))
    coldata = pd.DataFrame({"files": files, "names": ["a", "b"]})
    adata = tm.import_data(coldata, type="salmon", mixed_digest="mixed_ref_digests.json", quiet=True)
    assert adata.shape == (2, 3)
    np.testing.assert_array_equal(adata.layers["length"][0], [350.5, 450.5, 550.5])
    np.testing.assert_array_equal(adata.layers["abundance"][1], [10.0, 20.0, 30.0])
    qi = tm.get_quant_info(adata)
    assert qi["index_seq_hash"] == ["abc", "abc"]  # importData reshapes with hashType="oarfish": not collapsed
    res = tm.inspect_digests(adata)
    assert res.loc[0, "source"] == "GENCODE"
    assert res.loc[1, "small_digest"] == NOVEL[:6]
