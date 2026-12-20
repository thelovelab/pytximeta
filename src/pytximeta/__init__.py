"""pytximeta: transcript quantification import with reference identification and metadata.

A partial Python port of the Bioconductor package tximeta, returning AnnData
objects that can be passed to PyDESeq2.

Workflow::

    adata = import_data(coldata, type="oarfish")
    inspect_digests(adata)
    # optionally: make_linked_txome(...) / make_linked_txp_data(...)
    adata = update_metadata(adata, ranges=True)
    gdata = summarize_to_gene(adata)
"""

from ._import import import_data
from ._metadata import get_quant_info, inspect_digests, update_metadata
from ._registry import (
    get_cache_dir,
    get_txome_info,
    load_hashtable,
    load_linked_txome,
    make_linked_txome,
    make_linked_txp_data,
    set_cache_dir,
)
from ._summarize import summarize_to_gene

__all__ = [
    "get_cache_dir",
    "get_quant_info",
    "get_txome_info",
    "import_data",
    "inspect_digests",
    "load_hashtable",
    "load_linked_txome",
    "make_linked_txome",
    "make_linked_txp_data",
    "set_cache_dir",
    "summarize_to_gene",
    "update_metadata",
]
