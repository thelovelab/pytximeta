"""Compare pytximeta against the outputs of dev/compare_r.R.

Usage: python dev/compare_r.py OUTDIR [TXIMPORTDATA_EXTDATA]
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

import pytximeta as tm

out = Path(sys.argv[1])
extdata = Path(sys.argv[2] if len(sys.argv) > 2 else "/Users/love/bioc/tximportData/tximportData/inst/extdata")
names = [f"rep{i}" for i in (2, 3, 4)]
coldata = pd.DataFrame({"files": [str(extdata / "oarfish" / f"sgnex_h9_{n}.quant.gz") for n in names], "names": names})
a = tm.import_data(coldata, quiet=True)
start = np.tile(1_000_001 + np.arange(500) * 1000, 22)
novel = pd.DataFrame({
    "seqnames": np.repeat([f"chr{c}" for c in range(1, 23)], 500), "start": start, "end": start + 999, "strand": "+",
    "gene_id": [f"novel_gene{g}" for g in np.repeat(np.arange(1, 221), 50)], "type": "protein_coding",
}, index=[f"novel{i}" for i in range(1, 11001)])  # fmt: skip
r = tm.update_metadata(a, txp_data=novel, ranges=True)

rv = pd.read_csv(out / "r_var.csv", index_col=0)
assert list(rv.index) == list(r.var_names), "transcript rows differ"
for c in ["seqnames", "start", "end", "strand", "gene_id", "index"]:
    agree = (r.var[c].astype(str).to_numpy() == rv[c].astype(str).to_numpy()).mean()
    print(f"var {c}: {agree:.6f} agree")
rc = pd.read_csv(out / "r_counts.csv", index_col=0)
print("tx counts max abs diff:", np.abs(rc.to_numpy().T - r.X).max())


def rel(x, y):
    return np.nanmax(np.abs(x - y) / np.maximum(np.abs(y), 1e-8))


g = tm.summarize_to_gene(r)
for assay in ["counts", "abundance", "length"]:
    m = pd.read_csv(out / f"g_{assay}.csv", index_col=0)
    assert list(m.index) == list(g.var_names), f"gene order differs ({assay})"
    x = g.X if assay == "counts" else g.layers[assay]
    print(f"gene {assay}: max rel diff {rel(m.to_numpy().T, x):.2e}")
g2 = tm.summarize_to_gene(r, counts_from_abundance="lengthScaledTPM")
m = pd.read_csv(out / "g_lstpm.csv", index_col=0)
print(f"gene lengthScaledTPM counts: max rel diff {rel(m.to_numpy().T, g2.X):.2e}")
