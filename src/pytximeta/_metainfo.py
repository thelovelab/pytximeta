"""Reading quantifier metadata (JSON) alongside quantification files.

Ports of ``getMetaInfo``, ``customAuxDir``, ``readIndexSeqHash`` and
``reshapeMetaInfo`` from tximeta (R/metadata_helpers.R, R/tximeta.R).
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

INDEX_NAMES = ("annotated", "novel")
DIGEST_KEYS = tuple(f"{i}_transcripts_digest" for i in INDEX_NAMES)

_MISSING_META_MSG = """
  the quantification files exist, but the metadata files are missing.
  pytximeta (and other downstream software) require the entire output directory
  of salmon, or for oarfish the metadata files to be colocated with the
  quant files. The total output of salmon/oarfish includes files with
  critical metadata for pytximeta to work. Alternatively, use pytximport.
"""


def _read_json(path: Path) -> Any:
    with open(path) as fh:
        return json.load(fh)


def _custom_aux_dir(dir_: Path, aux_dir: str) -> str:
    """Salmon allows users to rename the auxiliary directory (recorded in cmd_info.json)."""
    cmd_info_path = dir_ / "cmd_info.json"
    if not cmd_info_path.exists():
        raise FileNotFoundError("metadata files are missing, pytximeta requires the full salmon output files")
    cmd_info = _read_json(cmd_info_path)
    return cmd_info.get("auxDir", aux_dir)


def get_meta_info(file: str | Path, type: str, mixed_digest: str | None = None) -> dict:
    """Read the quantifier's metadata JSON for one sample."""
    file = Path(file)
    dir_ = file.parent
    if type == "salmon":
        aux_dir = "aux_info"
        if not (dir_ / aux_dir).exists():
            aux_dir = _custom_aux_dir(dir_, aux_dir)
        json_path = dir_ / aux_dir / "meta_info.json"
    elif type in ("piscem", "oarfish"):
        json_path = dir_ / re.sub(r"\.quant(\.gz)?$", ".meta_info.json", file.name)
    else:
        raise ValueError("expected type = 'salmon', 'piscem', 'oarfish'")
    if not json_path.exists():
        raise FileNotFoundError(_MISSING_META_MSG)
    result = _read_json(json_path)

    if mixed_digest is not None:
        digest_path = dir_ / mixed_digest
        if not digest_path.exists():
            raise FileNotFoundError(f"mixed digest file not found: {digest_path}")
        result["digest"] = _read_json(digest_path)
    return result


def type2hash_type(type: str) -> str:
    return type if type in ("piscem", "oarfish") else "salmon"


def read_index_seq_hash(meta: dict, hash_type: str) -> str | None:
    """Pull the index sequence digest from a sample's metadata, by quantifier."""
    if hash_type == "salmon":
        return meta.get("index_seq_hash")
    if hash_type == "piscem":
        return (meta.get("signatures") or {}).get("sha256_seqs")
    if hash_type == "oarfish":
        return _digest_of(meta.get("digest") or {}, "annotated")
    raise ValueError(f"unknown hash type: {hash_type}")


def _digest_of(digest_list: dict, index: str) -> str | None:
    """sha256 of the sequences for `annotated` or `novel` from a sample's `digest` entry."""
    entry = digest_list.get(f"{index}_transcripts_digest")
    if entry is None:
        return None
    return entry["sha256_digests"]["sha256_seqs"]


def reshape_meta_info(meta_info: list[dict], hash_type: str) -> dict[str, list]:
    """Invert per-sample metadata into ``{tag: [value per sample]}``."""
    union_tags: list[str] = []
    for m in meta_info:
        for k in m:
            if k not in union_tags:
                union_tags.append(k)
    out: dict[str, Any] = {t: [m.get(t) for m in meta_info] for t in union_tags}
    if "eq_class_properties" in out and all(v in (None, [], {}) for v in out["eq_class_properties"]):
        del out["eq_class_properties"]
    if hash_type == "salmon":
        for tag in ("index_seq_hash", "index_name_hash"):
            if tag in out:
                if len(set(out[tag])) != 1:
                    raise ValueError(f"samples differ in `{tag}`")
                out[tag] = out[tag][0]
    return out


def digests_from_quant_info(quant_info: dict) -> dict[str, str]:
    """Annotated and novel sha256 digests, taken from the first sample."""
    digest_list = (quant_info.get("digest") or [None])[0] or {}
    if not all(k in digest_list for k in DIGEST_KEYS):
        raise ValueError("expected `annotated_transcripts_digest` and `novel_transcripts_digest` in quant_info['digest']")
    return {i: _digest_of(digest_list, i) for i in INDEX_NAMES}
