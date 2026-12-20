# TODO

## Upstream
- [ ] **pytximport: pandas 3 + pyarrow bug.** `read_tsv()` passes `na_filter=False` to the pyarrow engine, which pandas 3 rejects. The report is in `dev/pytximport-issue.md`. pytximeta works around it by passing its own reader through `custom_importer` (`_read_quant` in `src/pytximeta/_import.py`). Keep that reader even after the fix, because it is faster.
- [ ] **tximeta: `updateMetadata()` returns `gene_id` as a CharacterList.** As a result, a tx2gene table built from it is silently wrong. There are also two related issues: possibly undefined `rowdata` in `updateMetadata()`, and `summarizeToGene()` doesn't accept `updateMetadata()` output. Prompt: `dev/tximeta-fix-prompt.md`. After the fix, re-run the R comparison (see Verification below).

## Data / registries
- [ ] Decide how to sync `src/pytximeta/data/hashtable.csv` with tximeta. Options:
  - fetch it at runtime, with a cached copy and a fallback to the bundled one
  - a release-time check in CI that diffs it against tximeta devel

  Until then, run `scripts/update_hashtable.py`.
- [ ] Ensembl: GTF `transcript_id`s have no version, while quantification names do. R `importData` doesn't handle this either. Decide on a rule (e.g. use the GTF `transcript_version` attribute, or strip versions when matching), and make R and Python follow the same one.
- [ ] RefSeq GFF3: check that `tx_name`/`gene_id` from `parse_txps()` match `makeTxDbFromGFF`. pytximeta currently takes the name from `transcript_id`, then `Name`, then `ID`, and the gene from `Parent`.
- [ ] `tx_id` comes from the order of rows in the file. TxDb assigns its own internal IDs, so the two don't match. Document this, or drop the column.
- [ ] Check that the `novel` digest is the same in every sample (this is a TODO in R too).

## Features
- [ ] Gene-length offsets for PyDESeq2. This is the equivalent of `DESeqDataSetFromTximport`: normalization factors computed from `layers["length"]`. It could be done here as a helper, or contributed to PyDESeq2.
- [ ] Seqinfo: chromosome lengths and genome, e.g. stored in `uns`.
- [ ] Inferential replicates and `varReduce`.
- [ ] `add_ids()`: gene symbols and other IDs.
- [ ] Exon/CDS ranges.
- [ ] piscem support in `import_data`.

## Docs (Read the Docs)
Planned setup, following scverse/PyDESeq2 conventions:
- [ ] `docs/` with Sphinx:
  - `myst-parser` / `myst-nb`
  - `sphinx.ext.autosummary` + `numpydoc` (the docstrings are already numpydoc style)
  - `sphinx-autodoc-typehints`
  - `sphinx-book-theme`, or `scverse-doc` to match PyDESeq2
- [ ] Pages:
  - `index.md`: include the README
  - `api.md`: autosummary of the public functions
  - `tutorial.ipynb`: the oarfish example → inspect → link novel → update → summarize → PyDESeq2
  - `registries.md`: how digests, linked registries and the cache work
  - `changelog.md`
- [ ] Tutorial data: Read the Docs builders don't have tximportData, and downloading the GENCODE GTF in a build is slow. Commit the notebook with its outputs already run, and set `nb_execution_mode = "off"`; re-run it locally before each release. Alternatively, host a small test dataset (e.g. on Zenodo) and have the tutorial download it.
- [ ] `[project.optional-dependencies] doc = [...]` and `.readthedocs.yaml`:
  - `build.os: ubuntu-24.04`
  - `python: "3.12"`
  - `python.install: [{method: pip, path: ., extra_requirements: [doc]}]`
  - `sphinx.configuration: docs/conf.py`
  - `fail_on_warning: true`
- [ ] Import `thelovelab/pytximeta` on readthedocs.org, turn on PR preview builds, and add a docs badge to the README.

## Infrastructure
- [ ] GitHub Actions:
  - offline `pytest` on Python 3.11–3.13, with both pandas 2.x and 3.x
  - the network test (`-m network`) weekly or on manual trigger, with the GTF cached
- [ ] `ruff` + pre-commit; type checking.
- [ ] Version from git tags (`hatch-vcs`); release to PyPI, then bioconda.
- [ ] `CITATION.cff`, pointing to the tximeta paper.

## Verification against R
Run `Rscript dev/compare_r.R OUT` and then `python dev/compare_r.py OUT`. On the tximportData oarfish samples these scripts confirmed:
- matched transcript counts
- ranges, `gene_id` and `index`
- gene counts, abundance and length, and lengthScaledTPM, all agreeing to about 1e-13
