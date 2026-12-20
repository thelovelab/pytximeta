# pytximeta

[![test](https://github.com/thelovelab/pytximeta/actions/workflows/test.yaml/badge.svg)](https://github.com/thelovelab/pytximeta/actions/workflows/test.yaml)
[![docs](https://readthedocs.org/projects/pytximeta/badge/?version=latest)](https://pytximeta.readthedocs.io)

Documentation: <https://pytximeta.readthedocs.io>

A partial Python port of [tximeta](https://github.com/thelovelab/tximeta): import
transcript quantification, identify the reference transcriptome by its sequence digest,
and attach transcript metadata. Results are [AnnData](https://anndata.readthedocs.io)
objects, so they can be used with [PyDESeq2](https://github.com/scverse/PyDESeq2).

This port covers tximeta's newer workflow for **mixed reference sets** (`annotated` +
`novel` transcripts, as used by oarfish and salmon):

| tximeta (R)            | pytximeta                |
|------------------------|--------------------------|
| `importData()`         | `import_data()`          |
| `inspectDigests()`     | `inspect_digests()`      |
| `makeLinkedTxome()`    | `make_linked_txome()`    |
| `loadLinkedTxome()`    | `load_linked_txome()`    |
| `makeLinkedTxpData()`  | `make_linked_txp_data()` |
| `updateMetadata()`     | `update_metadata()`      |
| `summarizeToGene()`    | `summarize_to_gene()`    |

## Example

```python
import numpy as np
import pandas as pd
import pytximeta as tm

coldata = pd.DataFrame({
    "files": ["quants/rep1.quant.gz", "quants/rep2.quant.gz", "quants/rep3.quant.gz"],
    "names": ["rep1", "rep2", "rep3"],
    "condition": ["A", "B", "B"],
})

adata = tm.import_data(coldata, type="oarfish")   # samples x transcripts
tm.inspect_digests(adata)                          # which references were recognized?
#        index   source      organism release  genome linked_txome linked_txp_data small_digest
# 0  annotated  GENCODE  Homo sapiens      48  GRCh38        False           False       6fc626
# 1      novel     <NA>          <NA>    <NA>    <NA>         <NA>            <NA>       43158f

# link the novel digest to its metadata once (persists in the cache), or pass
# `txp_data=` to update_metadata() for one-time use
tm.make_linked_txp_data(digest=..., index_name="my_novel", txp_data=novel_df,
                        source="custom", organism="Homo sapiens", release="1", genome="GRCh38")

adata = tm.update_metadata(adata, ranges=True)     # adds var columns, downloads/caches the GTF
gdata = tm.summarize_to_gene(adata)                # samples x genes

from pydeseq2.dds import DeseqDataSet
gdata.X = np.round(gdata.X)
dds = DeseqDataSet(adata=gdata, design="~condition")
dds.deseq2()
```

For salmon, digests of the sub-indices come from a JSON written at index time:
`tm.import_data(coldata, type="salmon", mixed_digest="mixed_ref_digests.json")`.

## Built on pytximport

pytximeta builds on [pytximport](https://pytximport.complextissue.com), the Python
implementation of tximport, which it uses to read quantification files. The lead developer
of pytximport is Malte Kuehl, with Milagros N. Wong, Nicola Wanner, Stefan Bonn and Victor G. Puelles
([GitHub](https://github.com/complextissue/pytximport)). If you use pytximeta, please also
cite pytximport:

> Kuehl M, Wong MN, Wanner N, Bonn S, Puelles VG (2024). Gene count estimation with
> pytximport enables reproducible analysis of bulk RNA sequencing data in Python.
> *Bioinformatics*, btae700. [doi:10.1093/bioinformatics/btae700](https://doi.org/10.1093/bioinformatics/btae700)

## Data layout

- `X`: counts (samples x transcripts or genes); `layers["abundance"]`, `layers["length"]`
- `obs`: the columns of `coldata`, apart from `files`, indexed by `names`
- `var` after `update_metadata()`:
  - `tx_name`, `tx_id`, `gene_id`
  - `index`: `annotated`, `novel` or `user`
  - with `ranges=True`, also `seqnames`, `start`, `end` and `strand` (1-based, closed, as in GRanges)
- `var` after `summarize_to_gene()`: `tx_ids` (comma-separated) and the gene ranges
- `uns["tximeta"]`:
  - `tximeta_info`, `counts_from_abundance`, `txome_info`
  - `quant_info`: the quantifier metadata, stored as JSON so the object can be written to h5ad. Read it with `tm.get_quant_info(adata)`.

Differences from tximeta:
- Gene-level `layers["length"]` is computed as in tximport, but PyDESeq2 does not yet use it as an offset; R's `DESeqDataSetFromTximport` does. Until it does, use `counts_from_abundance="lengthScaledTPM"`.
- Ranges carry no seqinfo.

## Registries and cache

Digests are matched against, in the order given by `prefer`:
1. **linkedTxome**, from `make_linked_txome()`
2. **linkedTxpData**, from `make_linked_txp_data()`
3. the **pre-computed table**: `src/pytximeta/data/hashtable.csv`, copied from tximeta devel (GENCODE, Ensembl, RefSeq)

linkedTxome JSON files use the same format as tximeta's, so one file works in both R and Python.

The cache holds the linked registries, downloaded GTF/GFF files and parsed transcript ranges, as parquet. It lives in the platform user cache directory. Override it with `PYTXIMETA_CACHE` or `tm.set_cache_dir()`.

To refresh the pre-computed table: `python scripts/update_hashtable.py [branch]`.

## Development

```bash
python3 -m venv .venv
.venv/bin/pip install -e ../pytximport -e ../PyDESeq2 -e ".[test]"
.venv/bin/python -m pytest              # offline tests
.venv/bin/python -m pytest -m network   # downloads the GENCODE v48 GTF
.venv/bin/pip install -e ".[doc]"
.venv/bin/sphinx-build -M html docs docs/_build -W   # docs
.venv/bin/python dev/make_tutorial.py                # re-run the tutorial notebook
```

Real-data tests use tximportData's oarfish files. Set `TXIMPORTDATA` to the package's `inst/extdata` directory.
