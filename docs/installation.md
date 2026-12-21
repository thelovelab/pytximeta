# Installation

pytximeta requires Python 3.13 or newer. Install the development version from GitHub:

```bash
pip install git+https://github.com/thelovelab/pytximeta.git
```

Install PyDESeq2 too, for differential expression:

```bash
pip install pydeseq2
```

## Development

```bash
git clone https://github.com/thelovelab/pytximeta.git
cd pytximeta
python -m venv .venv
.venv/bin/pip install -e ".[test,doc]"
.venv/bin/python -m pytest                 # offline tests
.venv/bin/python -m pytest -m network      # downloads the GENCODE v48 GTF
.venv/bin/sphinx-build -M html docs docs/_build -W
```

The real-data tests use the oarfish files of the Bioconductor package
[tximportData](https://bioconductor.org/packages/tximportData). Set `TXIMPORTDATA` to its
`inst/extdata` directory; the tests are skipped when it is not found.
