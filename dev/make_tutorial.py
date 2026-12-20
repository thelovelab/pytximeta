"""Build and execute docs/tutorial.ipynb on the tximportData oarfish example.

Read the Docs does not execute notebooks (nb_execution_mode="off"), so re-run this
locally when the API changes, and commit the notebook with its outputs:

    python dev/make_tutorial.py [TXIMPORTDATA_EXTDATA]

A temporary cache is used, so linking in the tutorial does not touch your own registry.
Parsed GENCODE ranges are copied in from your user cache when present (else downloaded).
"""

import os
import shutil
import sys
import tempfile
from pathlib import Path

import nbformat
import platformdirs
from nbclient import NotebookClient

root = Path(__file__).resolve().parents[1]
extdata = sys.argv[1] if len(sys.argv) > 1 else "/Users/love/bioc/tximportData/tximportData/inst/extdata"

md, code = nbformat.v4.new_markdown_cell, nbformat.v4.new_code_cell
cells = [
    md("""# Tutorial: oarfish with annotated and novel transcripts

This tutorial uses the oarfish example from the Bioconductor package
[tximportData](https://bioconductor.org/packages/tximportData): long-read RNA-seq of H9
cells (SG-NEx), three replicates, quantified against an index made of GENCODE v48
transcripts (`--annotated`) plus 11,000 novel transcripts (`--novel`).

The workflow is:

1. {func}`~pytximeta.import_data`: import the quantification, without metadata
2. {func}`~pytximeta.inspect_digests`: see which reference sets were recognized
3. {func}`~pytximeta.make_linked_txp_data` (or {func}`~pytximeta.make_linked_txome`): link unrecognized digests to metadata
4. {func}`~pytximeta.update_metadata`: attach metadata and ranges
5. {func}`~pytximeta.summarize_to_gene`: gene-level summaries, e.g. for PyDESeq2"""),
    code("""import os
from pathlib import Path

import numpy as np
import pandas as pd

import pytximeta as tm"""),
    md("""## Import

`coldata` needs a `files` column and a `names` column; any other columns become sample
metadata in `obs`. For oarfish, the `.meta_info.json` file next to each `.quant` file holds
the digests of the reference sets."""),
    code("""# path to tximportData's inst/extdata directory
extdata = Path(os.environ.get("TXIMPORTDATA", "tximportData/inst/extdata"))
names = ["rep2", "rep3", "rep4"]
coldata = pd.DataFrame({
    "files": [str(extdata / "oarfish" / f"sgnex_h9_{n}.quant.gz") for n in names],
    "names": names,
})
adata = tm.import_data(coldata, type="oarfish")
adata"""),
    code("""adata.var_names[[0, 1, -2, -1]]"""),
    md("""## Inspect digests

The `annotated` digest matches GENCODE release 48 in the pre-computed table. The `novel`
digest is not known to pytximeta."""),
    code("""tm.inspect_digests(adata)"""),
    md("""## Link the novel transcripts

Here we make up transcript data for the novel transcripts. With real data these would come
from the assembly that produced them, e.g. a GTF from StringTie or IsoQuant. The table is
indexed by transcript name and has range columns (`seqnames`, `start`, `end`, `strand`)
plus any metadata."""),
    code("""n = 22 * 500
start = np.tile(1_000_001 + np.arange(500) * 1000, 22)
novel = pd.DataFrame(
    {
        "seqnames": np.repeat([f"chr{c}" for c in range(1, 23)], 500),
        "start": start,
        "end": start + 999,
        "strand": "+",
        "gene_id": [f"novel_gene{g}" for g in np.repeat(np.arange(1, 221), 50)],
        "type": "protein_coding",
    },
    index=[f"novel{i}" for i in range(1, n + 1)],
)
novel.head()"""),
    md("""Link these data to the novel digest, so that they are found again in later sessions.
(For one-time use, pass `txp_data=novel` to {func}`~pytximeta.update_metadata` instead.)"""),
    code("""digests = tm.inspect_digests(adata, full_digest=True)
novel_digest = digests.loc[digests["index"] == "novel", "digest"].item()

tm.make_linked_txp_data(
    digest=novel_digest,
    index_name="sgnex_novel",
    txp_data=novel,
    source="custom",
    organism="Homo sapiens",
    release="1",
    genome="GRCh38",
)
tm.inspect_digests(adata, count=True)"""),
    md("""`count` is the number of transcripts in `adata` found in each reference. Some
transcripts in the GENCODE FASTA are on scaffolds and patches that are not in the main
GENCODE GTF, so not all annotated transcripts get metadata."""),
    md("""## Update metadata

{func}`~pytximeta.update_metadata` adds the metadata of each reference to `var`, and the
`index` column records where they came from. With `ranges=True`, the ranges are added too,
and transcripts without ranges are dropped. The first time, the GENCODE GTF is downloaded
and parsed; the parsed ranges are cached."""),
    code("""adata = tm.update_metadata(adata, ranges=True)
adata"""),
    code("""adata.var.iloc[[0, 1, -2, -1]]"""),
    code("""adata.var["index"].value_counts()"""),
    md("""## Summarize to genes

Counts and abundances are summed over the transcripts of each gene, and length is the
abundance-weighted average transcript length. Gene ranges span their transcripts."""),
    code("""gdata = tm.summarize_to_gene(adata)
gdata"""),
    code("""gdata.var.head()"""),
    md("""## Differential expression with PyDESeq2

The gene-level AnnData can go straight to PyDESeq2, once counts are rounded. These three
replicates come from a single condition, so here we only estimate size factors and
dispersions; with a real design, set `design="~condition"` and call `dds.deseq2()`.

PyDESeq2 does not yet use `layers["length"]` as an offset, as DESeq2 does through
`DESeqDataSetFromTximport`. Until it does, `counts_from_abundance="lengthScaledTPM"` in
{func}`~pytximeta.summarize_to_gene` gives counts that correct for changes in transcript
length across samples."""),
    code("""from pydeseq2.dds import DeseqDataSet

gdata.X = np.round(gdata.X)
gdata.obs["group"] = "H9"
dds = DeseqDataSet(adata=gdata, design="~1", quiet=True)
dds.fit_size_factors()
dds.obs["size_factors"]"""),
    md("""## Saving

The AnnData can be written to h5ad, metadata included. The quantifier metadata are kept
as JSON in `uns`; read them back with {func}`~pytximeta.get_quant_info`."""),
    code("""qi = tm.get_quant_info(adata)
sorted(qi)[:8]"""),
]

nb = nbformat.v4.new_notebook(cells=cells)
nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}

with tempfile.TemporaryDirectory() as cache:
    user_cache = Path(platformdirs.user_cache_dir("pytximeta"))
    for f in user_cache.glob("txpRngs-*.parquet"):
        shutil.copy(f, cache)
    os.environ["PYTXIMETA_CACHE"] = cache
    os.environ["TXIMPORTDATA"] = extdata
    NotebookClient(nb, timeout=1200, kernel_name="python3", resources={"metadata": {"path": str(root)}}).execute()

# drop execution noise: progress bars from pytximport
for cell in nb.cells:
    if cell.cell_type == "code":
        cell.outputs = [
            o for o in cell.outputs
            if not (o.get("output_type") == "stream" and o.get("name") == "stderr" and ("it/s]" in o.get("text", "") or not o.get("text", "").strip()))
        ]
out = root / "docs" / "tutorial.ipynb"
nbformat.write(nb, out)
print(f"wrote {out}")
