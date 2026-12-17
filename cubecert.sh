#!/usr/bin/env bash
# Recheck the published 448 cubes and their coverage formula.
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
"${PYTHON:-python3}" "$ROOT/verify_all.py" --stage graph --jobs-file "$ROOT/certs/cubejobs.txt" --output-dir "${1:-build/recheck-last-case}"
