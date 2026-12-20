from datetime import datetime
from importlib.metadata import metadata

from scverse_doc.config import DEFAULTS
from scverse_doc.registry import intersphinx

info = metadata("pytximeta")
project = info["Name"]
author = "Michael Love"
copyright = f"{datetime.now():%Y}, {author}"
version = release = info["Version"]
urls = dict(pu.split(", ") for pu in info.get_all("Project-URL"))
source_repository = urls["Source"]

extensions = [
    "scverse_doc",
    "sphinx_autodoc_typehints",
]

add_module_names = False
myst_url_schemes = ("http", "https", "mailto")
typehints_defaults = "braces"
always_use_bars_union = True

intersphinx_mapping = {
    **intersphinx(),
    "pytximport": ("https://pytximport.readthedocs.io/en/latest/", None),
    "pydeseq2": ("https://pydeseq2.readthedocs.io/en/latest/", None),
}

exclude_patterns = [*DEFAULTS.exclude_patterns, "README.md"]

html_static_path = ["_static"]
html_show_sourcelink = False
html_title = "pytximeta"

nitpick_ignore = [
    # private module paths that autodoc resolves for public classes
    ("py:class", "anndata._core.anndata.AnnData"),
    ("py:class", "pandas.core.frame.DataFrame"),
]
