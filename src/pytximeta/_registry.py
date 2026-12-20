"""Digest registries: pre-computed hashtable, linkedTxome and linkedTxpData.

Ports of ``getTxomeInfo``, ``findDigestMatch``, ``findDigestMatchPrecomputed``
(R/get_txome_txpdata.R) and ``makeLinkedTxome``, ``loadLinkedTxome``,
``makeLinkedTxpData`` (R/linkedTxome.R).

tximeta keeps its registries in a BiocFileCache; pytximeta keeps them as plain
files in a cache directory (see :func:`get_cache_dir`):

- ``linkedTxomeTbl.json`` / ``linkedTxpDataTbl.json``: lists of records with the
  same fields as tximeta's tibbles
- ``txpdata-<digest[:32]>.parquet``: transcript data linked with
  :func:`make_linked_txp_data`
- ``txpRngs-<basename(gtf)>.parquet``: parsed transcript ranges from GTF/GFF files
- ``gtf/``: downloaded GTF/GFF files
"""

from __future__ import annotations

import json
import os
from functools import cache
from importlib import resources
from pathlib import Path
from typing import Any, Iterable

import pandas as pd
import platformdirs

from ._logging import message

REGISTRIES = ("txome", "txpdata", "precomputed")
RANGE_COLS = ["seqnames", "start", "end", "strand"]
_STD_SOURCES = ("GENCODE", "Ensembl")
_TXOME_FIELDS = ["index", "source", "organism", "release", "genome", "fasta", "gtf", "sha256"]
_TXPDATA_FIELDS = ["index", "source", "organism", "release", "genome", "digest", "digestType"]

_cache_dir: Path | None = None


# --- cache directory ----------------------------------------------------------


def get_cache_dir() -> Path:
    """Directory where pytximeta stores linked registries, GTF files and parsed ranges.

    Resolved from :func:`set_cache_dir`, then the ``PYTXIMETA_CACHE`` environment
    variable, then the platform user cache directory.
    """
    if _cache_dir is not None:
        path = _cache_dir
    elif os.environ.get("PYTXIMETA_CACHE"):
        path = Path(os.environ["PYTXIMETA_CACHE"])
    else:
        path = Path(platformdirs.user_cache_dir("pytximeta"))
    path.mkdir(parents=True, exist_ok=True)
    return path


def set_cache_dir(path: str | os.PathLike | None) -> None:
    """Set the pytximeta cache directory for this session (``None`` restores the default)."""
    global _cache_dir
    _cache_dir = Path(path).expanduser() if path is not None else None


# --- pre-computed hashtable ---------------------------------------------------


@cache
def load_hashtable() -> pd.DataFrame:
    """tximeta's table of pre-computed digests for GENCODE, Ensembl and RefSeq."""
    with resources.files("pytximeta").joinpath("data/hashtable.csv").open() as fh:
        return pd.read_csv(fh, dtype=str, keep_default_na=False)


def _find_precomputed(digest: str, quiet: bool) -> dict | None:
    ht = load_hashtable()
    hits = ht.index[ht["sha256"] == digest]
    if len(hits) == 0:
        return None
    info: dict[str, Any] = ht.loc[hits[0]].to_dict()
    if " " in info["fasta"]:
        info["fasta"] = info["fasta"].split(" ")
    info["linked_txome"] = False
    info["linked_txp_data"] = False
    if not quiet:
        message(f"found matching transcriptome:\n[ {info['source']} - {info['organism']} - release {info['release']} ]")
    return info


# --- linked registries --------------------------------------------------------


def _tbl_path(type: str) -> Path:
    return get_cache_dir() / f"linked{type}Tbl.json"


def _read_linked_tbl(type: str) -> list[dict]:
    path = _tbl_path(type)
    if not path.exists():
        return []
    with open(path) as fh:
        return json.load(fh)


def _write_linked_tbl(type: str, tbl: list[dict]) -> None:
    path = _tbl_path(type)
    tmp = path.with_suffix(".json.tmp")
    with open(tmp, "w") as fh:
        json.dump(tbl, fh, indent=2)
    tmp.replace(path)


def _find_linked(digest: str, which_registry: str, quiet: bool) -> dict | None:
    type = {"txome": "Txome", "txpdata": "TxpData"}[which_registry]
    digest_field = "sha256" if type == "Txome" else "digest"
    matches = [rec for rec in _read_linked_tbl(type) if rec.get(digest_field) == digest]
    if not matches:
        return None
    if len(matches) > 1 and not quiet:
        message("found multiple matching digests, using first match")
    info = dict(matches[0])
    info["linked_txome"] = type == "Txome"
    info["linked_txp_data"] = type == "TxpData"
    if not quiet:
        message(
            f"found matching linked{type}:\n[ {info.get('source')} - {info.get('organism')} - release {info.get('release')} ]"
        )
    return info


def _stash_linked_thing(lt: dict, type: str) -> None:
    """Add or replace (keyed by `index`) a record in a linked registry."""
    tbl = _read_linked_tbl(type)
    idx = [i for i, rec in enumerate(tbl) if rec.get("index") == lt["index"]]
    if not tbl:
        message(f"saving linked{type} in cache (first time)")
        tbl = [lt]
    elif idx:
        if tbl[idx[0]] == lt:
            message(f"linked{type} metadata was same as already in cache")
        else:
            message(f"linked{type} metadata was different than that in cache, replacing")
            tbl[idx[0]] = lt
    else:
        message(f"saving linked{type} in cache")
        tbl.append(lt)
    _write_linked_tbl(type, tbl)


def get_txome_info(digest: str, prefer: Iterable[str] = REGISTRIES, quiet: bool = False) -> dict | None:
    """Look up a digest in the registries, in the `prefer` order; ``None`` if no match."""
    prefer = list(prefer)
    _check_prefer(prefer)
    if digest is None:
        return None
    for which_registry in prefer:
        if which_registry in ("txome", "txpdata"):
            info = _find_linked(digest, which_registry, quiet)
        else:
            info = _find_precomputed(digest, quiet)
        if info is not None:
            return info
    return None


def _check_prefer(prefer: list[str]) -> None:
    bad = [p for p in prefer if p not in REGISTRIES]
    if bad:
        raise ValueError(f"`prefer` elements must be in {REGISTRIES}, got {bad}")


def _standardize_capitalization(source: str) -> str:
    for src in _STD_SOURCES:
        if source.lower() == src.lower():
            return src
    return source


def _note_precomputed(digest: str) -> None:
    if _find_precomputed(digest, quiet=True) is not None:
        message("NOTE: this digest matches one in the pre-computed digest table")


def make_linked_txome(
    *,
    digest: str | None = None,
    index_name: str | None = None,
    index_dir: str | os.PathLike | None = None,
    source: str,
    organism: str,
    release: str,
    genome: str,
    fasta: str | list[str],
    gtf: str,
    write: bool = True,
    json_file: str | os.PathLike | None = None,
) -> None:
    """Link a transcriptome digest to its FASTA and GTF/GFF, in the local registry.

    Python port of tximeta's ``makeLinkedTxome()``. Give either `digest` (with
    `index_name`) or `index_dir` (a salmon index, whose ``SeqHash`` is read).
    With ``write=True`` the record is also written as JSON, in the same format as
    tximeta, so it can be shared and loaded in R (``loadLinkedTxome``) or Python
    (:func:`load_linked_txome`).

    `gtf` may be a local path or an http(s)/ftp URL. Like tximeta, the GTF's
    basename is used as the key for cached parsed ranges, so it should be
    distinctive.
    """
    if (digest is None) == (index_dir is None):
        raise ValueError("specify exactly one of `digest` or `index_dir`")
    if index_dir is not None:
        index_dir = Path(index_dir)
        message(f"reading digest from index_dir: .../{index_dir.name}")
        index_json = index_dir / "info.json"
        if not index_json.exists():
            index_json = index_dir / "header.json"
        with open(index_json) as fh:
            index_list = json.load(fh)
        digest = index_list["value0"]["SeqHash"] if "value0" in index_list else index_list["SeqHash"]
        index = index_dir.name
    else:
        if index_name is None:
            raise ValueError("`index_name` is required when `digest` is given")
        message(f"linking file-based metadata to digest: {digest[:6]}...")
        index = index_name

    _note_precomputed(digest)
    source = _standardize_capitalization(source)
    lt = {
        "index": index,
        "source": source,
        "organism": organism,
        "release": str(release),
        "genome": genome,
        "fasta": [fasta] if isinstance(fasta, str) else list(fasta),
        "gtf": str(gtf),
        "sha256": digest,
    }
    if write:
        if json_file is None:
            json_file = f"{index_dir}.json" if index_dir is not None else f"{index}.json"
        message(f"writing linkedTxome to {json_file}")
        # tximeta writes a one-row tibble with jsonlite: a list of one record
        with open(json_file, "w") as fh:
            json.dump([lt], fh, indent=2)
    _stash_linked_thing(lt, "Txome")


def load_linked_txome(json_file: str | os.PathLike) -> None:
    """Load a linkedTxome JSON (written by pytximeta or tximeta) into the local registry."""
    with open(json_file) as fh:
        obj = json.load(fh)
    recs = obj if isinstance(obj, list) else [obj]
    for rec in recs:
        lt = {k: rec.get(k) for k in _TXOME_FIELDS}
        # jsonlite may unbox single values in lists; normalize types
        for k in _TXOME_FIELDS:
            if k != "fasta" and isinstance(lt[k], list) and len(lt[k]) == 1:
                lt[k] = lt[k][0]
        if isinstance(lt["fasta"], str):
            lt["fasta"] = [lt["fasta"]]
        lt["release"] = str(lt["release"])
        _stash_linked_thing(lt, "Txome")


def _txp_data_path(digest: str) -> Path:
    return get_cache_dir() / f"txpdata-{digest[:32]}.parquet"


def make_linked_txp_data(
    *,
    digest: str,
    index_name: str,
    txp_data: pd.DataFrame,
    source: str,
    organism: str,
    release: str,
    genome: str,
    digest_type: str = "sha256",
) -> None:
    """Link a digest directly to transcript data (lightweight alternative to a GTF).

    Python port of tximeta's ``makeLinkedTxpData()``. `txp_data` plays the role of
    a GRanges: a DataFrame indexed by transcript name, with range columns
    ``seqnames``, ``start``, ``end``, ``strand`` (1-based, closed) plus any
    metadata columns (e.g. ``gene_id``).
    """
    message(f"linking user-provided metadata to digest: {digest[:6]}...")
    if not isinstance(txp_data, pd.DataFrame):
        raise TypeError("`txp_data` must be a pandas DataFrame")
    missing = [c for c in RANGE_COLS if c not in txp_data.columns]
    if missing:
        raise ValueError(f"`txp_data` must have range columns {RANGE_COLS}; missing {missing}")
    if not txp_data.index.is_unique:
        raise ValueError("`txp_data` index (transcript names) must be unique")
    _note_precomputed(digest)
    lt = {
        "index": index_name,
        "source": _standardize_capitalization(source),
        "organism": organism,
        "release": str(release),
        "genome": genome,
        "digest": digest,
        "digestType": digest_type,
    }
    path = _txp_data_path(digest)
    if path.exists():
        message("a txp_data object for this digest was already saved in cache, replacing")
    else:
        message("saving txp_data object in cache")
    out = txp_data.copy()
    out.index = out.index.astype(str)
    out.to_parquet(path)
    _stash_linked_thing(lt, "TxpData")
