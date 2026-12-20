"""import_data(): port of tximeta's ``importData()`` (R/mixed_reference.R)."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from functools import partial
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from pytximport import tximport
from pytximport.definitions import TranscriptData

from ._logging import message
from ._metainfo import DIGEST_KEYS, get_meta_info, read_index_seq_hash, reshape_meta_info, type2hash_type

# column semantics follow R tximport for each quantifier
_COLUMNS = {
    "oarfish": {"id": "tname", "length": "len", "counts": "num_reads", "abundance": "num_reads"},
    "salmon": {"id": "Name", "length": "EffectiveLength", "counts": "NumReads", "abundance": "TPM"},
}


def _pkg_version() -> str:
    try:
        return version("pytximeta")
    except PackageNotFoundError:
        return "unknown"


def _read_quant(
    file_path,
    id_column: str,
    counts_column: str,
    length_column: str,
    abundance_column: str,
    **_ignored,
) -> TranscriptData:
    """Fast quantification reader handed to pytximport as `custom_importer`.

    Uses pandas' pyarrow engine (multi-threaded parsing, transparent gzip).
    """
    usecols = list(dict.fromkeys([id_column, length_column, counts_column, abundance_column]))
    dtype = {c: "float64" for c in usecols}
    dtype[id_column] = "str"
    try:
        df = pd.read_csv(file_path, sep="\t", usecols=usecols, dtype=dtype, engine="pyarrow")
    except FileNotFoundError as e:
        raise ImportError(f"The file does not exist: {file_path}") from e
    return TranscriptData(
        transcript_id=df[id_column].to_numpy(dtype=str).tolist(),
        counts=df[counts_column].to_numpy(),
        length=df[length_column].to_numpy(),
        abundance=df[abundance_column].to_numpy(),
        inferential_replicates=None,
    )


def _make_metadata(type: str) -> dict:
    return {
        "tximeta_info": {
            "version": _pkg_version(),
            "type": type,
            "import_time": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        }
    }


def import_data(
    coldata: pd.DataFrame,
    type: str = "oarfish",
    mixed_digest: str | None = None,
    quiet: bool = False,
    **kwargs,
) -> ad.AnnData:
    """Import quantification across mixed (annotated + novel) reference transcripts.

    Port of tximeta's ``importData()``. Transcript-level data are imported (via
    pytximport) without attaching transcript metadata; use :func:`inspect_digests`
    to see which reference sets were recognized and :func:`update_metadata` to
    attach metadata (and optionally ranges).

    Parameters
    ----------
    coldata
        DataFrame with columns ``files`` and ``names``. Other columns are kept as
        sample metadata in ``obs``.
    type
        ``"oarfish"`` (digests recorded natively) or ``"salmon"`` (requires
        `mixed_digest`).
    mixed_digest
        For salmon, the filename (relative to each sample's quantification
        directory) of the JSON with per-sub-index digests, e.g.
        ``"mixed_ref_digests.json"``.
    quiet
        Suppress messages.
    **kwargs
        Passed to :func:`pytximport.tximport`.

    Returns
    -------
    AnnData with samples as observations and transcripts as variables:
    ``X`` = counts, ``layers["abundance"]``, ``layers["length"]``, and
    quantifier metadata in ``uns["tximeta"]["quant_info"]``.
    """
    if type not in ("oarfish", "salmon"):
        raise ValueError("import_data() supports type='oarfish' and type='salmon'")
    if type == "salmon" and mixed_digest is None:
        raise ValueError(
            "for type='salmon', provide `mixed_digest` with the filename of the per-sub-index "
            "digest JSON (e.g. 'mixed_ref_digests.json')"
        )
    if not {"files", "names"} <= set(coldata.columns):
        raise ValueError("`coldata` must have columns 'files' and 'names'")
    files = [str(f) for f in coldata["files"]]
    names = [str(n) for n in coldata["names"]]
    if len(set(names)) != len(names):
        raise ValueError("`coldata['names']` must be unique")
    missing = [f for f in files if not Path(f).exists()]
    if missing:
        raise FileNotFoundError(f"quantification files not found: {missing}")

    metadata = _make_metadata(type)

    # metadata JSON first: cheap, and fails early on mismatched indices
    meta_info = [get_meta_info(f, type=type, mixed_digest=mixed_digest) for f in files]
    hash_type = type2hash_type(type)
    hashes = [read_index_seq_hash(m, hash_type) for m in meta_info]
    if len(set(hashes)) > 1:
        raise ValueError("the samples do not share the same index, and cannot be imported")
    digest_list = meta_info[0].get("digest") or {}
    if not all(k in digest_list for k in DIGEST_KEYS):
        raise ValueError(
            "import_data() is designed for mixed `annotated` and `novel` transcript references; "
            "for a single reference, use pytximport to import all transcripts"
        )
    # TODO (as in tximeta): also check the novel digest is consistent across samples
    # stored as a JSON string: the raw metadata (nested, with nulls) is not h5ad-serializable;
    # use get_quant_info(adata) to get it back as a dict
    metadata["quant_info"] = json.dumps(reshape_meta_info(meta_info, hash_type="oarfish"))

    cols = _COLUMNS[type]
    importer = partial(
        _read_quant,
        id_column=cols["id"],
        counts_column=cols["counts"],
        length_column=cols["length"],
        abundance_column=cols["abundance"],
    )
    tx_kwargs = dict(
        data_type=type,
        return_transcript_data=True,
        ignore_transcript_version=False,
        ignore_after_bar=True,
        output_type="anndata",
        custom_importer=importer,
    )
    tx_kwargs.update(kwargs)
    txi = tximport(files, **tx_kwargs)

    metadata["counts_from_abundance"] = txi.uns.get("counts_from_abundance") or "no"

    obs = coldata.drop(columns=["files"]).copy()
    obs.index = pd.Index(names, name=None)
    obs = obs.drop(columns=["names"])
    var = pd.DataFrame(index=pd.Index(np.asarray(txi.var_names, dtype=str), name=None))

    adata = ad.AnnData(
        X=np.asarray(txi.X, dtype=np.float64),
        obs=obs,
        var=var,
        layers={
            "abundance": np.asarray(txi.obsm["abundance"], dtype=np.float64),
            "length": np.asarray(txi.obsm["length"], dtype=np.float64),
        },
        uns={"tximeta": metadata},
    )
    if not adata.var_names.is_unique:
        raise ValueError("transcript names are not unique after stripping characters after '|'")

    if not quiet:
        message(
            "returning un-ranged AnnData, see functions:\n"
            "-- inspect_digests() to check matching digests\n"
            "-- make_linked_txome()/make_linked_txp_data() to link digests to metadata\n"
            "-- update_metadata() to update metadata and optionally add ranges"
        )
    return adata
