# pytximeta

pytximeta imports transcript quantification from oarfish and salmon, identifies the
reference transcriptome from its sequence digest, and attaches transcript metadata and
ranges. It is a partial Python port of the Bioconductor package
[tximeta](https://bioconductor.org/packages/tximeta). Reading of quantification files is done by
[pytximport](https://pytximport.complextissue.com). Results are
{class}`~anndata.AnnData` objects, ready for [PyDESeq2](https://pydeseq2.readthedocs.io).

The port covers tximeta's workflow for **mixed reference sets**: an `annotated`
reference (e.g. GENCODE) combined with `novel` transcripts in one index.

```python
import pytximeta as tm

adata = tm.import_data(coldata, type="oarfish")   # samples x transcripts
tm.inspect_digests(adata)                          # which references were recognized?
adata = tm.update_metadata(adata, ranges=True)     # attach metadata and ranges
gdata = tm.summarize_to_gene(adata)                # samples x genes
```

::::{grid} 1 2 2 3
:gutter: 3

:::{grid-item-card} {octicon}`desktop-download;1.5em;sd-mr-1` Installation
:link: installation
:link-type: doc

Install pytximeta with pip.
:::

:::{grid-item-card} {octicon}`play;1.5em;sd-mr-1` Tutorial
:link: tutorial
:link-type: doc

From oarfish output to a PyDESeq2 analysis.
:::

:::{grid-item-card} {octicon}`code-square;1.5em;sd-mr-1` API reference
:link: api
:link-type: doc

Every function, with its parameters and return values.
:::

:::{grid-item-card} {octicon}`database;1.5em;sd-mr-1` Registries and cache
:link: registries
:link-type: doc

How digests are matched, and where metadata is stored.
:::

:::{grid-item-card} {octicon}`mark-github;1.5em;sd-mr-1` GitHub
:link: https://github.com/thelovelab/pytximeta

Read the source, report a bug, or open a pull request.
:::
::::

## Built on pytximport

pytximeta builds on [pytximport](https://pytximport.complextissue.com), the Python
implementation of tximport, which it uses to read quantification files. The lead developer
of pytximport is Malte Kuehl, with Milagros N. Wong, Nicola Wanner, Stefan Bonn and Victor G. Puelles
([GitHub](https://github.com/complextissue/pytximport)). If you use pytximeta, please also
cite pytximport:

> Kuehl M, Wong MN, Wanner N, Bonn S, Puelles VG (2024). Gene count estimation with
> pytximport enables reproducible analysis of bulk RNA sequencing data in Python.
> *Bioinformatics*, btae700. [doi:10.1093/bioinformatics/btae700](https://doi.org/10.1093/bioinformatics/btae700)

```{toctree}
:caption: Getting started
:hidden:
:maxdepth: 1

installation
tutorial
```

```{toctree}
:caption: Reference
:hidden:
:maxdepth: 1

api
registries
tximeta
changelog
```

```{toctree}
:caption: Project
:hidden:
:maxdepth: 1

GitHub <https://github.com/thelovelab/pytximeta>
```
