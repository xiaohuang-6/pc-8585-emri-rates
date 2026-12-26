#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

python3 -B scripts/verify_all.py

if [[ "${RUN_MANIFEST_CHECK:-1}" == "1" && -f manifest.json ]]; then
  python3 -B - <<'PY'
import hashlib, json, sys
from pathlib import Path
root = Path(".").resolve()
m = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
files = m["files"]
bad = []
for rel, exp in sorted(files.items()):
    p = root / rel
    if not p.is_file():
        bad.append((rel, "MISSING"))
        continue
    got = hashlib.sha256(p.read_bytes()).hexdigest()
    if got != exp:
        bad.append((rel, "HASH_MISMATCH"))
if bad:
    print("MANIFEST_CHECK=FAIL", bad, file=sys.stderr)
    sys.exit(1)
print(f"MANIFEST_CHECK=PASS ({len(files)} files)")
PY
fi

if [[ "${RUN_TAMPER_TESTS:-0}" == "1" ]]; then
  python3 -B scripts/tamper_tests.py
fi

PYC_COUNT="$(find "$ROOT" -path "$ROOT/.git" -prune -o \( -name '*.pyc' -o -name '__pycache__' \) -print | wc -l)"
echo "PYC_COUNT=$PYC_COUNT"
test "$PYC_COUNT" -eq 0
