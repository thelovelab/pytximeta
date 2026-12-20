# Registries and cache

## Digests

oarfish records a SHA-256 digest of the sequences in each part of a mixed index: the
`annotated` and the `novel` transcripts. For salmon, a JSON file written at indexing time
holds the same digests; pass its name to {func}`~pytximeta.import_data` as `mixed_digest`.

{func}`~pytximeta.inspect_digests` and {func}`~pytximeta.update_metadata` look up each
digest in three registries, in the order given by `prefer` (by default, the order below):

`txome`
: linkedTxomes, created with {func}`~pytximeta.make_linked_txome`. A digest is linked to a
  FASTA and a GTF/GFF file (local path or URL). Use this for references that are not
  pre-computed, or to point a known digest at a local GTF.

`txpdata`
: linkedTxpData, created with {func}`~pytximeta.make_linked_txp_data`. A digest is linked
  directly to a table of transcripts (ranges and metadata), with no GTF needed. This suits
  novel transcripts, e.g. from a de novo assembly.

`precomputed`
: The pre-computed table from tximeta, with digests of GENCODE, Ensembl and RefSeq releases
  (see {func}`~pytximeta.load_hashtable`).

For one-time use, transcript data can also be passed to
{func}`~pytximeta.update_metadata` as `txp_data`; those transcripts are marked
`index = "user"`.

## Transcript data

Transcript data are tables indexed by transcript name, with range columns `seqnames`,
`start`, `end`, `strand` (1-based, closed, as in Bioconductor's GRanges) and metadata
columns such as `gene_id`. For a matched GTF/GFF, only the transcript rows are parsed,
giving `tx_id`, `tx_name` and `gene_id`.

## Cache

The cache holds:

- `linkedTxomeTbl.json`, `linkedTxpDataTbl.json`: the linked registries
- `txpdata-<digest>.parquet`: transcript data from {func}`~pytximeta.make_linked_txp_data`
- `gtf/`: downloaded GTF/GFF files
- `txpRngs-<gtf name>.parquet`: parsed transcript data, so each GTF is parsed only once

Its location is the platform's user cache directory, unless set with the
`PYTXIMETA_CACHE` environment variable or {func}`~pytximeta.set_cache_dir`
(see {func}`~pytximeta.get_cache_dir`).

## Sharing linked transcriptomes

{func}`~pytximeta.make_linked_txome` also writes the link as JSON, in the same format as
tximeta's `makeLinkedTxome()`. Load it in Python with {func}`~pytximeta.load_linked_txome`,
or in R with `tximeta::loadLinkedTxome()`.
