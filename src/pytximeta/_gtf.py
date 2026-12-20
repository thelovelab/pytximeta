"""Transcript data for a matched digest: GTF/GFF download + parsing, or linked txp_data.

Python counterpart of tximeta's ``getTxpsFromTxome`` / ``getRanges(type="txp")``.
Instead of building a TxDb/EnsDb, the GTF/GFF is streamed once, only transcript
rows are kept, and the result is cached as parquet (keyed like tximeta's BFC
entries, ``txpRngs-<basename(gtf)>``).

Transcript data is returned as a DataFrame indexed by transcript name with
columns ``seqnames, start, end, strand`` (1-based, closed, as in GRanges) and
``tx_id, gene_id, tx_name``.
"""

from __future__ import annotations

import gzip
import io
import shutil
import urllib.request
from pathlib import Path
from urllib.parse import urlparse

import pandas as pd

from ._logging import message
from ._registry import RANGE_COLS, _txp_data_path, get_cache_dir

# feature types treated as transcripts in GFF3 (cf. GenomicFeatures' transcript types)
_GFF3_TX_TYPES = {
    "transcript", "mRNA", "lnc_RNA", "lncRNA", "ncRNA", "rRNA", "tRNA", "snRNA", "snoRNA",
    "miRNA", "primary_transcript", "antisense_RNA", "scRNA", "Y_RNA", "RNase_MRP_RNA",
    "RNase_P_RNA", "telomerase_RNA", "vault_RNA", "pseudogenic_transcript", "unconfirmed_transcript",
    "C_gene_segment", "D_gene_segment", "J_gene_segment", "V_gene_segment",
}  # fmt: skip


def _is_url(x: str) -> bool:
    return urlparse(x).scheme in ("http", "https", "ftp")


def _local_gtf(gtf: str) -> Path:
    """Local path for the GTF/GFF, downloading into the cache if `gtf` is a URL."""
    if not _is_url(gtf):
        path = Path(gtf).expanduser()
        if not path.exists():
            raise FileNotFoundError(f"GTF/GFF file not found: {gtf}")
        return path
    dest_dir = get_cache_dir() / "gtf"
    dest_dir.mkdir(exist_ok=True)
    dest = dest_dir / Path(urlparse(gtf).path).name
    if not dest.exists():
        message(f"downloading {gtf}")
        tmp = dest.with_name(dest.name + ".part")
        with urllib.request.urlopen(gtf) as resp, open(tmp, "wb") as fh:
            shutil.copyfileobj(resp, fh, length=1 << 20)
        tmp.replace(dest)
    return dest


def _open(path: Path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rb") if magic == b"\x1f\x8b" else open(path, "rb")


def _is_gff3(path: Path) -> bool:
    name = path.name.lower()
    return ".gff" in name and ".gtf" not in name


def _read_feature_rows(path: Path, keep) -> pd.DataFrame:
    """Stream the file, keeping only lines whose feature type passes `keep` (bytes -> bool)."""
    buf = io.BytesIO()
    with _open(path) as fh:
        for line in fh:
            if line.startswith(b"#"):
                continue
            parts = line.split(b"\t", 3)
            if len(parts) > 2 and keep(parts[2]):
                buf.write(line)
    buf.seek(0)
    cols = ["seqnames", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]
    return pd.read_csv(
        buf, sep="\t", header=None, names=cols, usecols=["seqnames", "type", "start", "end", "strand", "attributes"],
        dtype={"seqnames": str, "type": str, "start": "int64", "end": "int64", "strand": str, "attributes": str},
        engine="c", quoting=3,
    )  # fmt: skip


def _attr(attrs: pd.Series, key: str, gff3: bool) -> pd.Series:
    pat = rf'(?:^|;)\s*{key}=([^;]*)' if gff3 else rf'(?:^|;)\s*{key} "([^"]*)"'
    return attrs.str.extract(pat, expand=False)


def parse_txps(gtf_path: Path) -> pd.DataFrame:
    """Parse transcript rows from a GTF or GFF3 file."""
    gff3 = _is_gff3(gtf_path)
    if gff3:
        tx_types = {t.encode() for t in _GFF3_TX_TYPES}
        df = _read_feature_rows(gtf_path, lambda t: t in tx_types)
        # only transcript-like features with a parent gene
        parent = _attr(df["attributes"], "Parent", True)
        df = df[parent.notna()].copy()
        tx_name = _attr(df["attributes"], "transcript_id", True)
        tx_name = tx_name.fillna(_attr(df["attributes"], "Name", True)).fillna(_attr(df["attributes"], "ID", True))
        gene_id = _attr(df["attributes"], "Parent", True).str.split(",").str[0]
    else:
        df = _read_feature_rows(gtf_path, lambda t: t == b"transcript")
        tx_name = _attr(df["attributes"], "transcript_id", False)
        gene_id = _attr(df["attributes"], "gene_id", False)
    out = pd.DataFrame(
        {
            "seqnames": df["seqnames"].to_numpy(),
            "start": df["start"].to_numpy(),
            "end": df["end"].to_numpy(),
            "strand": df["strand"].to_numpy(),
            "tx_id": range(1, len(df) + 1),
            "gene_id": gene_id.to_numpy(),
            "tx_name": tx_name.to_numpy(),
        }
    )
    out = out[out["tx_name"].notna()]
    out = out[~out["tx_name"].duplicated()]
    out.index = pd.Index(out["tx_name"].to_numpy(), name=None)
    return out


def get_txps_from_txome(txome_info: dict) -> pd.DataFrame:
    """Transcript data for a registry match (pre-computed, linkedTxome or linkedTxpData)."""
    if txome_info.get("linked_txp_data"):
        path = _txp_data_path(txome_info["digest"])
        if not path.exists():
            raise FileNotFoundError(f"txp_data for digest {txome_info['digest'][:32]} was expected in cache: {path}")
        return pd.read_parquet(path)

    gtf = txome_info.get("gtf")
    if not gtf:
        raise ValueError("matched transcriptome has no `gtf` location")
    gtf_base = Path(urlparse(gtf).path).name if _is_url(gtf) else Path(gtf).name
    cache_path = get_cache_dir() / f"txpRngs-{gtf_base}.parquet"
    if cache_path.exists():
        message("loading existing transcript ranges")
        return pd.read_parquet(cache_path)
    message("generating transcript ranges")
    txps = parse_txps(_local_gtf(gtf))
    txps.to_parquet(cache_path)
    return txps


__all__ = ["RANGE_COLS", "get_txps_from_txome", "parse_txps"]
