"""summarize_to_gene(): port of tximeta/tximport ``summarizeToGene``.

Transcript-to-gene aggregation (R's ``rowsum``) is done with a sparse
transcripts x genes indicator matrix ``G``: for a samples x transcripts matrix
``M``, gene sums are ``M @ G``, a single sparse-dense product per assay.
"""

from __future__ import annotations

import warnings
from typing import Literal

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ._logging import message
from ._registry import RANGE_COLS


def _indicator(codes: np.ndarray, n_groups: int) -> sp.csr_matrix:
    """Sparse (n_items x n_groups) 0/1 matrix with a single 1 per row at `codes`."""
    n = len(codes)
    return sp.csr_matrix((np.ones(n, dtype=np.float64), (np.arange(n), codes)), shape=(n, n_groups))


def _rowsum(mat, G: sp.csr_matrix) -> np.ndarray:
    """Sum the columns (transcripts) of samples x transcripts `mat` into genes."""
    if sp.issparse(mat):
        return np.asarray((mat @ G).todense())
    return np.asarray((G.T @ np.asarray(mat, dtype=np.float64).T).T)


def _replace_missing_length(length: np.ndarray, ave_gene: np.ndarray) -> np.ndarray:
    """Port of tximport's replaceMissingLength, in samples x genes orientation.

    Genes with NaN length in all samples get the mean transcript length for the
    gene; genes NaN in some samples get the geometric mean over the others.
    """
    nan = np.isnan(length)
    if not nan.any():
        return length
    all_nan = nan.all(axis=0)
    some_nan = nan.any(axis=0) & ~all_nan
    out = length.copy()
    if all_nan.any():
        out[:, all_nan] = ave_gene[all_nan]
    if some_nan.any():
        sub = length[:, some_nan]
        with np.errstate(divide="ignore"):
            geo = np.exp(np.nanmean(np.log(sub), axis=0))
        out[:, some_nan] = np.where(np.isnan(sub), geo, sub)
    return out


def _counts_from_abundance(counts: np.ndarray, abundance: np.ndarray, length: np.ndarray, method: str) -> np.ndarray:
    """Port of tximport's makeCountsFromAbundance (samples x genes)."""
    counts_sum = counts.sum(axis=1)
    if method == "lengthScaledTPM":
        new = abundance * length.mean(axis=0)
    elif method == "scaledTPM":
        new = abundance
    else:
        raise ValueError("expecting 'lengthScaledTPM' or 'scaledTPM'")
    new_sum = new.sum(axis=1)
    return new * (counts_sum / new_sum)[:, None]


def _gene_ranges(
    var: pd.DataFrame, codes: np.ndarray, genes: pd.Index, abundance: np.ndarray, G: sp.csr_matrix, assign: str
) -> pd.DataFrame:
    rng = var[RANGE_COLS].copy()
    rng["code"] = codes
    grp = rng.groupby("code", sort=True)
    seqnames = grp["seqnames"].agg(lambda s: s.iloc[0] if s.nunique(dropna=False) == 1 else pd.NA)
    strand = grp["strand"].agg(lambda s: s.iloc[0] if s.nunique(dropna=False) == 1 else pd.NA)
    out = pd.DataFrame(
        {
            "seqnames": pd.array(seqnames.to_numpy(), dtype="string"),
            "start": pd.array(grp["start"].min().to_numpy(), dtype="Int64"),
            "end": pd.array(grp["end"].max().to_numpy(), dtype="Int64"),
            "strand": pd.array(strand.to_numpy(), dtype="string"),
        },
        index=genes,
    )
    if assign == "abundant":
        # isoform proportions per sample, averaged over samples where the gene is expressed
        gene_tot = _rowsum(abundance, G)[:, codes]
        with np.errstate(invalid="ignore", divide="ignore"):
            prop = np.where(gene_tot > 0, abundance / gene_tot, np.nan)
            mean_prop = np.nanmean(prop, axis=0) if prop.size else prop
        mean_prop = np.asarray(mean_prop)
        df = pd.DataFrame({"code": codes, "prop": mean_prop, "tx": var.index, "start": var["start"], "end": var["end"]})
        expressed = df.dropna(subset=["prop"])
        best = expressed.loc[expressed.groupby("code")["prop"].idxmax()]
        isoform = pd.Series(pd.NA, index=genes, dtype="string")
        max_prop = pd.Series(np.nan, index=genes)
        idx = genes[best["code"].to_numpy()]
        isoform[idx] = best["tx"].to_numpy()
        max_prop[idx] = best["prop"].to_numpy()
        out.loc[idx, "start"] = best["start"].to_numpy()
        out.loc[idx, "end"] = best["end"].to_numpy()
        out["isoform"] = isoform
        out["max_prop"] = max_prop
    return out


def summarize_to_gene(
    adata: ad.AnnData,
    gene_col: str = "gene_id",
    tx2gene: pd.DataFrame | None = None,
    counts_from_abundance: Literal["no", "scaledTPM", "lengthScaledTPM"] = "no",
    assign_ranges: Literal["range", "abundant"] = "range",
) -> ad.AnnData:
    """Summarize transcript-level quantification to the gene level.

    Port of tximeta's ``summarizeToGene()`` (which calls tximport's): counts and
    abundance are summed over transcripts per gene, and length is the
    abundance-weighted average transcript length.

    Parameters
    ----------
    adata
        Transcript-level AnnData (e.g. from :func:`update_metadata`), with counts
        in ``X`` and ``layers["abundance"]``, ``layers["length"]``.
    gene_col
        Column of ``adata.var`` giving the gene for each transcript.
    tx2gene
        Optional DataFrame overriding `gene_col`: first column transcript names,
        second column gene IDs.
    counts_from_abundance
        ``"no"``, ``"scaledTPM"`` or ``"lengthScaledTPM"`` (see tximport).
    assign_ranges
        If ``var`` has range columns: ``"range"`` gives each gene the total range
        of its isoforms; ``"abundant"`` the range of its most abundant isoform
        (averaging isoform proportions over samples), adding columns
        ``isoform`` and ``max_prop``.

    Returns
    -------
    Gene-level AnnData (genes sorted, as with R's ``rowsum``) with counts in
    ``X``, ``layers["abundance"]``, ``layers["length"]``, and ``var["tx_ids"]``
    (comma-separated transcript names per gene).
    """
    if counts_from_abundance not in ("no", "scaledTPM", "lengthScaledTPM"):
        raise ValueError("counts_from_abundance must be 'no', 'scaledTPM' or 'lengthScaledTPM'")
    if assign_ranges not in ("range", "abundant"):
        raise ValueError("assign_ranges must be 'range' or 'abundant'")
    for layer in ("abundance", "length"):
        if layer not in adata.layers:
            raise ValueError(f"expected layer '{layer}'")

    tximeta = dict(adata.uns.get("tximeta", {}))
    incoming = tximeta.get("counts_from_abundance") or "no"
    if counts_from_abundance == "no" and incoming != "no":
        warnings.warn(
            f"the incoming counts have counts_from_abundance='{incoming}', and so the original counts are no "
            f"longer accessible; using counts_from_abundance='{incoming}'",
            stacklevel=2,
        )
        counts_from_abundance = incoming

    if tx2gene is not None:
        t2g = tx2gene.iloc[:, :2].astype(str)
        t2g = t2g.drop_duplicates(subset=t2g.columns[0])
        gene_of_tx = pd.Series(t2g.iloc[:, 1].to_numpy(), index=t2g.iloc[:, 0].to_numpy())
        gene_ids = gene_of_tx.reindex(adata.var_names)
        if gene_ids.isna().all():
            raise ValueError(
                "None of the transcripts are present in the first column of tx2gene. "
                f"Example IDs (data): {list(adata.var_names[:3])}; (tx2gene): {list(t2g.iloc[:3, 0])}"
            )
    else:
        if gene_col not in adata.var.columns:
            raise ValueError(f"`adata.var` has no column '{gene_col}'; run update_metadata() or provide `tx2gene`")
        gene_ids = adata.var[gene_col]
    gene_ids = pd.Series(gene_ids.to_numpy(), index=adata.var_names)

    keep = gene_ids.notna().to_numpy()
    n_missing = int((~keep).sum())
    if n_missing:
        message(f"transcripts missing gene_id: {n_missing}")
    if not keep.any():
        raise ValueError("no transcripts have a gene_id")
    sub = adata[:, keep] if n_missing else adata
    codes, genes = pd.factorize(gene_ids[keep].astype(str), sort=True)
    genes = pd.Index(np.asarray(genes, dtype=str), name=None)
    G = _indicator(codes, len(genes))

    counts_tx = sub.X
    abundance_tx = np.asarray(sub.layers["abundance"], dtype=np.float64)
    length_tx = np.asarray(sub.layers["length"], dtype=np.float64)

    abundance = _rowsum(abundance_tx, G)
    counts = _rowsum(counts_tx, G)
    weighted = _rowsum(abundance_tx * length_tx, G)
    with np.errstate(invalid="ignore", divide="ignore"):
        length = weighted / abundance
    ave_tx = length_tx.mean(axis=0)
    ave_gene = (G.T @ ave_tx) / np.asarray(G.sum(axis=0)).ravel()
    length = _replace_missing_length(length, ave_gene)

    if counts_from_abundance != "no":
        counts = _counts_from_abundance(counts, abundance, length, counts_from_abundance)

    # transcript IDs per gene
    tx_names = np.asarray(sub.var_names, dtype=str)
    order = np.argsort(codes, kind="stable")
    bounds = np.searchsorted(codes[order], np.arange(len(genes) + 1))
    tx_ids = [",".join(tx_names[order[bounds[g] : bounds[g + 1]]]) for g in range(len(genes))]
    var = pd.DataFrame({"tx_ids": pd.array(tx_ids, dtype="string")}, index=genes)

    if all(c in sub.var.columns for c in RANGE_COLS):
        message(f"assign_ranges='{assign_ranges}': gene ranges assigned by "
                + ("isoform abundance" if assign_ranges == "abundant" else "total range of isoforms"))  # fmt: skip
        rng = _gene_ranges(sub.var, codes, genes, abundance_tx, G, assign_ranges)
        var = pd.concat([rng, var], axis=1)
        tximeta["assign_ranges"] = assign_ranges

    tximeta["counts_from_abundance"] = counts_from_abundance
    tximeta["level"] = "gene"
    return ad.AnnData(
        X=counts,
        obs=adata.obs.copy(),
        var=var,
        layers={"abundance": abundance, "length": length},
        uns={**{k: v for k, v in adata.uns.items() if k != "tximeta"}, "tximeta": tximeta},
    )
