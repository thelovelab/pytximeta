# Relation to tximeta

pytximeta ports tximeta's workflow for mixed reference sets. Where tximeta calls tximport to read
quantification files, pytximeta calls {func}`pytximport.tximport` (see
[Built on pytximport](index.md#built-on-pytximport)). Its results agree with
tximeta and tximport (to about 1e-13 for gene-level summaries on the tximportData oarfish
example).

| tximeta (R)            | pytximeta                                  |
|------------------------|--------------------------------------------|
| `importData()`         | {func}`~pytximeta.import_data`             |
| `inspectDigests()`     | {func}`~pytximeta.inspect_digests`         |
| `makeLinkedTxome()`    | {func}`~pytximeta.make_linked_txome`       |
| `loadLinkedTxome()`    | {func}`~pytximeta.load_linked_txome`       |
| `makeLinkedTxpData()`  | {func}`~pytximeta.make_linked_txp_data`    |
| `updateMetadata()`     | {func}`~pytximeta.update_metadata`         |
| `summarizeToGene()`    | {func}`~pytximeta.summarize_to_gene`       |

## Data layout

A SummarizedExperiment is features x samples; an AnnData is samples x features.

| SummarizedExperiment          | AnnData                                     |
|-------------------------------|---------------------------------------------|
| `assay(se, "counts")`         | `adata.X`                                   |
| `assay(se, "abundance")`      | `adata.layers["abundance"]`                 |
| `assay(se, "length")`         | `adata.layers["length"]`                    |
| `colData(se)`                 | `adata.obs`                                 |
| `rowData(se)`, `rowRanges(se)`| `adata.var` (ranges as `seqnames`, `start`, `end`, `strand` columns) |
| `metadata(se)`                | `adata.uns["tximeta"]`                      |

`metadata(se)$quantInfo` is stored as a JSON string, so the AnnData can be written to
h5ad; read it with {func}`~pytximeta.get_quant_info`.

## Not yet ported

- the single-reference `tximeta()` function (use pytximport, or `import_data` for mixed references)
- seqinfo (chromosome lengths and genome)
- `addIds()`, `addExons()`, `addCDS()`, `splitSE()`, alevin
- inferential replicates
- gene length as an offset in DESeq2 (`DESeqDataSetFromTximport`): PyDESeq2 does not use
  `layers["length"]` yet. Until it does, consider `counts_from_abundance="lengthScaledTPM"`.
