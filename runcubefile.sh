#!/usr/bin/env bash
# usage: runcubefile.sh JOBSFILE DONEFLAG [OUTPUTDIR]
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
"${PYTHON:-python3}" "$ROOT/verify_all.py" --stage graph --jobs-file "${1:?missing job file}" --output-dir "${3:-build/recheck}"
printf 'DONE\n' > "${2:?missing done flag}"
