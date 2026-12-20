"""inspect_digests() and update_metadata(): ports of tximeta's ``inspectDigests()``
and ``updateMetadata()`` (R/mixed_reference.R)."""

from __future__ import annotations

import json
from typing import Iterable, Mapping

import anndata as ad
import numpy as np
import pandas as pd

from ._dtypes import STR_DTYPE, na_str, to_str
from ._gtf import get_txps_from_txome
from ._logging import message
from ._metainfo import INDEX_NAMES, digests_from_quant_info
from ._registry import RANGE_COLS, REGISTRIES, _check_prefer, get_txome_info

_ALL_INDEX_NAMES = (*INDEX_NAMES, "user")
_INFO_COLS = ["source", "organism", "release", "genome", "linked_txome", "linked_txp_data"]


def get_quant_info(adata: ad.AnnData) -> dict:
    """Quantifier metadata from :func:`import_data`, as ``{tag: [value per sample]}``.

    Stored in ``adata.uns["tximeta"]["quant_info"]`` as a JSON string so that the
    AnnData can be written to h5ad.
    """
    try:
        qi = adata.uns["tximeta"]["quant_info"]
    except KeyError as e:
        raise ValueError("expected `uns['tximeta']['quant_info']`, as produced by import_data()") from e
    return json.loads(qi) if isinstance(qi, str) else dict(qi)


def _quant_info(obj: ad.AnnData | Mapping) -> dict:
    if isinstance(obj, ad.AnnData):
        return get_quant_info(obj)
    return dict(obj)


def inspect_digests(
    adata: ad.AnnData | Mapping,
    prefer: Iterable[str] = REGISTRIES,
    full_digest: bool = False,
    count: bool = False,
) -> pd.DataFrame:
    """Inspect digest matches for the `annotated` and `novel` indices.

    Port of tximeta's ``inspectDigests()``. Each index digest is looked up in the
    registries (linkedTxome, linkedTxpData, pre-computed) in the `prefer` order.

    Parameters
    ----------
    adata
        AnnData from :func:`import_data`, or its ``uns["tximeta"]["quant_info"]``.
    prefer
        Order of registries to search: any of ``"txome"``, ``"txpdata"``,
        ``"precomputed"``.
    full_digest
        Add the full digest as a column, in addition to the 6-character version.
    count
        Count the transcripts of `adata` found in each matched reference (requires
        loading transcript data; `adata` must be an AnnData).

    Returns
    -------
    DataFrame with one row per index (``annotated``, ``novel``).
    """
    prefer = list(prefer)
    _check_prefer(prefer)
    if count and not isinstance(adata, ad.AnnData):
        raise ValueError("count=True requires the AnnData (transcript names), not just quant_info")
    digests = digests_from_quant_info(_quant_info(adata))
    txome_info = {i: get_txome_info(digests[i], prefer, quiet=True) for i in INDEX_NAMES}

    rows = []
    for i in INDEX_NAMES:
        info = txome_info[i] or {}
        row = {"index": i, **{c: info.get(c) for c in _INFO_COLS}, "small_digest": (digests[i] or "")[:6]}
        if full_digest:
            row["digest"] = digests[i]
        if count:
            row["count"] = 0
            if txome_info[i] is not None:
                txps = get_txps_from_txome(txome_info[i])
                row["count"] = int(adata.var_names.isin(txps.index).sum())
        rows.append(row)
    out = pd.DataFrame(rows)
    for c in ("index", "source", "organism", "release", "genome", "small_digest", "digest"):
        if c in out.columns:
            out[c] = to_str(out[c])
    for c in ("linked_txome", "linked_txp_data"):
        out[c] = out[c].astype("boolean")
    return out


def _nullable(s: pd.Series) -> pd.Series:
    """Cast to a dtype with a missing value (Int64, boolean, float, str), and that writes to h5ad."""
    if pd.api.types.is_bool_dtype(s):
        return s.astype("boolean")
    if pd.api.types.is_integer_dtype(s):
        return s.astype("Int64")
    if pd.api.types.is_float_dtype(s):
        return s.astype("float64")
    if isinstance(s.dtype, pd.CategoricalDtype) or pd.api.types.is_object_dtype(s) or pd.api.types.is_string_dtype(s):
        return to_str(s)
    return s


def _merge_txp_data(var: pd.DataFrame, to_add: pd.DataFrame, row_idx: np.ndarray, index_name: str) -> pd.DataFrame:
    """Port of mergeTxpDataIntoRowData: fill `to_add` (already in match order) into rows `row_idx`."""
    for col in to_add.columns:
        values = _nullable(to_add[col]).to_numpy()
        if col not in var.columns:
            dtype = _nullable(to_add[col]).dtype
            var[col] = na_str(var.index) if dtype == STR_DTYPE else pd.Series(pd.NA, index=var.index, dtype=dtype)
        try:
            var.iloc[row_idx, var.columns.get_loc(col)] = values
        except (TypeError, ValueError):
            # incompatible types across sources (e.g. int vs str): fall back to string
            var[col] = to_str(var[col], coerce=True)
            var.iloc[row_idx, var.columns.get_loc(col)] = to_str(pd.Series(values), coerce=True).to_numpy()
    if "index" not in var.columns:
        var["index"] = na_str(var.index)
    var.iloc[row_idx, var.columns.get_loc("index")] = index_name
    return var


def _split_ranges(df: pd.DataFrame) -> tuple[pd.DataFrame | None, pd.DataFrame]:
    """Split a transcript DataFrame into (ranges, metadata columns)."""
    if all(c in df.columns for c in RANGE_COLS):
        return df[RANGE_COLS], df.drop(columns=RANGE_COLS)
    return None, df


def update_metadata(
    adata: ad.AnnData,
    txp_data: pd.DataFrame | None = None,
    ranges: bool = False,
    prefer: Iterable[str] = REGISTRIES,
    order: Iterable[str] = _ALL_INDEX_NAMES,
    key: Mapping[str, str] | None = None,
) -> ad.AnnData:
    """Attach transcript metadata (and optionally ranges) to :func:`import_data` output.

    Port of tximeta's ``updateMetadata()``. Metadata come from digest matches in
    the registries (linkedTxome, linkedTxpData, pre-computed), and optionally
    from `txp_data` on a one-time basis (marked ``index = "user"``).

    Parameters
    ----------
    adata
        AnnData from :func:`import_data`.
    txp_data
        DataFrame of transcript metadata to use for transcripts without a digest
        match. Transcript names are taken from the ``key["user"]`` column if
        present, otherwise from the index. If it has columns ``seqnames``,
        ``start``, ``end``, ``strand`` it is treated as ranges (like a GRanges).
    ranges
        Add range columns (``seqnames``, ``start``, ``end``, ``strand``) to
        ``var``; transcripts without range data are dropped.
    prefer
        Order of registries to search when matching digests.
    order
        Order in which to apply metadata from the indices: ``"annotated"``,
        ``"novel"``, ``"user"`` (the `txp_data`).
    key
        For each index, the name of the column to hold transcript names
        (and for ``"user"``, the column of `txp_data` to match on).
        Defaults to ``"tx_name"`` for all.

    Returns
    -------
    A new AnnData with updated ``var``.
    """
    order = list(order)
    prefer = list(prefer)
    _check_prefer(prefer)
    if any(o not in _ALL_INDEX_NAMES for o in order):
        raise ValueError(f"`order` elements must be in {_ALL_INDEX_NAMES}")
    key = {**{i: "tx_name" for i in _ALL_INDEX_NAMES}, **(key or {})}
    if any(k not in _ALL_INDEX_NAMES for k in key):
        raise ValueError(f"`key` names must be in {_ALL_INDEX_NAMES}")

    digests = digests_from_quant_info(_quant_info(adata))
    txome_info = {i: get_txome_info(digests[i], prefer, quiet=True) for i in INDEX_NAMES}

    adata = adata.copy()
    var = adata.var.copy()
    var_names = adata.var_names
    range_parts: list[pd.DataFrame] = []

    for i in order:
        if i in INDEX_NAMES:
            if txome_info[i] is None:
                message(f"--{i}: no transcript metadata found\n  consider using `make_linked_txome()` or `make_linked_txp_data()`")
                continue
            txps = get_txps_from_txome(txome_info[i])
            rngs, to_add = _split_ranges(txps)
            names_txps = txps.index
        else:  # user
            if txp_data is None:
                break
            if not isinstance(txp_data, pd.DataFrame):
                raise TypeError("`txp_data` must be a pandas DataFrame")
            rngs, to_add = _split_ranges(txp_data)
            names_txps = pd.Index(txp_data[key[i]].astype(str)) if key[i] in txp_data.columns else txp_data.index.astype(str)

        # first occurrence of each name, as with R's match()
        first = ~names_txps.duplicated()
        names_u = names_txps[first]
        pos = names_u.get_indexer(var_names)
        row_idx = np.flatnonzero(pos >= 0)
        if len(row_idx) == 0:
            message(f"--{i}: no matching transcripts")
            continue
        message(f"--{i}: adding metadata for {len(row_idx)} transcripts")
        src_idx = np.flatnonzero(first)[pos[row_idx]]
        to_add = to_add.iloc[src_idx].reset_index(drop=True)

        if ranges and rngs is not None:
            part = rngs.iloc[src_idx].copy()
            part.index = var_names[row_idx]
            range_parts.append(part)

        if var.shape[1] == 0:
            var[key[i]] = to_str(np.asarray(var_names, dtype=str), index=var.index)
        var = _merge_txp_data(var, to_add, row_idx, index_name=i)

    adata.var = var
    adata.uns["tximeta"] = dict(adata.uns["tximeta"])
    adata.uns["tximeta"]["txome_info"] = {
        i: {k: v for k, v in txome_info[i].items() if v is not None} for i in INDEX_NAMES if txome_info[i] is not None
    }

    if ranges:
        if range_parts:
            all_rngs = pd.concat(range_parts)
            all_rngs = all_rngs[~all_rngs.index.duplicated()]
        else:
            all_rngs = pd.DataFrame(columns=RANGE_COLS)
        keep = var_names.isin(all_rngs.index)
        if keep.sum() < adata.n_vars:
            message(f"building ranged AnnData: subsetting to {keep.sum()} out of {adata.n_vars} rows with range data")
        adata = adata[:, keep].copy()
        rng = all_rngs.loc[adata.var_names]
        rng = pd.DataFrame(
            {
                "seqnames": to_str(rng["seqnames"], coerce=True).to_numpy(),
                "start": rng["start"].astype("int64").to_numpy(),
                "end": rng["end"].astype("int64").to_numpy(),
                "strand": to_str(rng["strand"], coerce=True).to_numpy(),
            },
            index=adata.var_names,
        )
        adata.var = pd.concat([rng, adata.var.drop(columns=RANGE_COLS, errors="ignore")], axis=1)

    return adata
