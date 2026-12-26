#!/usr/bin/env python3
"""Generate deterministic SHA-256 manifest.json over all repo files (excluding .git and manifest.json)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def main() -> None:
    entries: dict[str, str] = {}
    for p in sorted(REPO_ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(REPO_ROOT).as_posix()
        if rel.startswith(".git/") or rel == "manifest.json":
            continue
        if "__pycache__/" in rel or rel.endswith(".pyc"):
            continue
        entries[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
    manifest = {
        "problem": "PC-8585",
        "file_count": len(entries),
        "hash_algorithm": "sha256",
        "files": entries,
    }
    (REPO_ROOT / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"WROTE manifest.json ({len(entries)} files)")


if __name__ == "__main__":
    main()
