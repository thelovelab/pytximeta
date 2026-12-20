import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import pytximeta

GENCODE48 = "6fc626c828b7a342ab0c6ff753055761989bf0e2306370e8766fedf45ad3adb3"
NOVEL = "f" * 64
TXIMPORTDATA = Path(os.environ.get("TXIMPORTDATA", "/Users/love/bioc/tximportData/tximportData/inst/extdata"))

# 3 genes, 8 annotated transcripts; 4 novel transcripts
ANNOT = [
    ("ENST01.1", "ENSG01.1", "chr1", 100, 500, "+"),
    ("ENST02.1", "ENSG01.1", "chr1", 150, 600, "+"),
    ("ENST03.2", "ENSG01.1", "chr1", 120, 400, "+"),
    ("ENST04.1", "ENSG02.3", "chr2", 1000, 3000, "-"),
    ("ENST05.1", "ENSG02.3", "chr2", 1500, 2500, "-"),
    ("ENST06.1", "ENSG03.1", "chrX", 50, 80, "+"),
    ("ENST07.1", "ENSG03.1", "chrX", 60, 90, "+"),
    ("ENST08.1", "ENSG03.1", "chrX", 40, 85, "+"),
]
NOVEL_TX = ["novel1", "novel2", "novel3", "novel4"]


def _digest_block(sha):
    return {"seqcol_digest": {"level": 1}, "sha256_digests": {"sha256_names": "x" * 64, "sha256_seqs": sha}}


def _meta(annot=GENCODE48, novel=NOVEL, with_novel=True):
    digest = {"annotated_transcripts_digest": _digest_block(annot)}
    if with_novel:
        digest["novel_transcripts_digest"] = _digest_block(novel)
    return {"prob_model": "no_coverage", "num_bootstraps": 0, "alignments": None, "digest": digest}


def _names_with_bars():
    return [f"{t}|{g}|-|-|NAME|SYM|100|protein_coding|" for t, g, *_ in ANNOT] + NOVEL_TX


@pytest.fixture
def rng():
    return np.random.default_rng(1)


@pytest.fixture
def oarfish_dir(tmp_path, rng):
    """Three oarfish samples with GENCODE-style bar-delimited names."""
    d = tmp_path / "oarfish"
    d.mkdir()
    names = _names_with_bars()
    files = []
    for s in range(3):
        counts = rng.integers(0, 200, size=len(names)).astype(float)
        counts[5] = 0  # ENST06 zero everywhere -> gene ENSG03 partly unexpressed
        if s == 0:
            counts[5:8] = 0  # gene ENSG03 unexpressed in sample 0 -> length fallback
        df = pd.DataFrame({"tname": names, "len": rng.integers(200, 3000, size=len(names)), "num_reads": counts})
        f = d / f"sample{s}.quant.gz"
        with gzip.open(f, "wt") as fh:
            df.to_csv(fh, sep="\t", index=False)
        (d / f"sample{s}.meta_info.json").write_text(json.dumps(_meta()))
        files.append(str(f))
    return d, files


@pytest.fixture
def coldata(oarfish_dir):
    _, files = oarfish_dir
    return pd.DataFrame({"files": files, "names": ["s1", "s2", "s3"], "condition": ["A", "B", "B"]})


@pytest.fixture
def gtf_file(tmp_path):
    lines = ["##description: tiny test GTF"]
    for t, g, chrom, start, end, strand in ANNOT:
        attrs = f'gene_id "{g}"; transcript_id "{t}"; gene_type "protein_coding";'
        lines.append("\t".join([chrom, "TEST", "transcript", str(start), str(end), ".", strand, ".", attrs]))
        lines.append("\t".join([chrom, "TEST", "exon", str(start), str(end), ".", strand, ".", attrs]))
    for g in sorted({a[1] for a in ANNOT}):
        rows = [a for a in ANNOT if a[1] == g]
        attrs = f'gene_id "{g}"; gene_type "protein_coding";'
        lines.insert(1, "\t".join([rows[0][2], "TEST", "gene", "1", "9999", ".", rows[0][5], ".", attrs]))
    f = tmp_path / "tiny.v1.annotation.gtf.gz"
    with gzip.open(f, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    return f


@pytest.fixture(autouse=True)
def cache_dir(tmp_path, monkeypatch):
    """Isolated cache for every test."""
    d = tmp_path / "cache"
    monkeypatch.setenv("PYTXIMETA_CACHE", str(d))
    pytximeta.set_cache_dir(None)
    return d


@pytest.fixture
def linked_gtf(gtf_file, tmp_path):
    """Link the GENCODE 48 digest to the tiny local GTF (linkedTxome takes priority over pre-computed)."""
    pytximeta.make_linked_txome(
        digest=GENCODE48,
        index_name="tiny_index",
        source="LocalGENCODE",
        organism="Homo sapiens",
        release="48",
        genome="GRCh38",
        fasta="tiny.fa.gz",
        gtf=str(gtf_file),
        json_file=tmp_path / "tiny_index.json",
    )
    return gtf_file


@pytest.fixture
def novel_ranges():
    return pd.DataFrame(
        {
            "seqnames": ["chr5"] * 4,
            "start": [10, 20, 30, 40],
            "end": [15, 25, 35, 45],
            "strand": ["+", "+", "-", "-"],
            "gene_id": ["novel_gene1", "novel_gene1", "novel_gene2", "novel_gene2"],
            "type": "lncRNA",
        },
        index=NOVEL_TX,
    )
