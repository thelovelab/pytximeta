# Changelog

Versions come from git tags (e.g. `v0.1.0`). Changes not yet in a release are listed
under "Unreleased".

## Unreleased

- First version of pytximeta, a partial port of tximeta's workflow for mixed reference
  sets: `import_data()`, `inspect_digests()`, `update_metadata()` and
  `summarize_to_gene()`, returning AnnData objects for use with PyDESeq2.
- Digest registries: tximeta's pre-computed table, plus linkedTxome
  (`make_linked_txome()`, `load_linked_txome()`) and linkedTxpData
  (`make_linked_txp_data()`). linkedTxome JSON files are compatible with tximeta.
- Quantification files are read through pytximport, with a faster reader for oarfish
  and salmon files.
- Gene-level summaries use a sparse transcript-to-gene matrix, and agree with tximport to
  about 1e-13 on the tximportData oarfish example.
- Requires pytximport 0.14 or newer, and with it Python 3.13, numpy 2.3 and pandas 2.3.
- Results can be written to h5ad under both pandas 2 and pandas 3.
- Documentation on Read the Docs, with a tutorial.
