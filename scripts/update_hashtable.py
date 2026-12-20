"""Re-download tximeta's pre-computed digest table into the package.

Stopgap until a sync mechanism between tximeta (R) and pytximeta is decided.
Usage: python scripts/update_hashtable.py [branch]
"""

import sys
import urllib.request
from pathlib import Path

branch = sys.argv[1] if len(sys.argv) > 1 else "devel"
url = f"https://raw.githubusercontent.com/thelovelab/tximeta/{branch}/inst/extdata/hashtable.csv"
dest = Path(__file__).resolve().parents[1] / "src" / "pytximeta" / "data" / "hashtable.csv"

with urllib.request.urlopen(url) as resp:
    data = resp.read()
header = data.split(b"\n", 1)[0].decode()
assert header.split(",") == ["source", "organism", "release", "genome", "fasta", "gtf", "sha256"], header
dest.write_bytes(data)
print(f"wrote {dest} ({data.count(b'\n') - 1} digests) from {url}")
