#!/usr/bin/env bash
# usage: certjob.sh JOBJSON OUTPREFIX ; env NN MM
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# Relative arguments are interpreted from the caller's working directory.
out="$("${PYTHON:-python3}" -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "${2:?missing output prefix}")"
job=${1:?missing job JSON}
mkdir -p -- "$(dirname -- "$out")"
for f in "$out.cnf" "$out.drat" "$out.lrat" "$out.solve.json"; do
  [[ ! -e "$f" ]] || { echo "Refusing to overwrite $f; choose a fresh output prefix" >&2; exit 1; }
done
cd "$ROOT"
JOB="$job" OUT="$out" "${PYTHON:-python3}" gen/certify.py "$("${PYTHON:-python3}" -c 'import json,sys; print(json.dumps(json.loads(sys.argv[1])["vec"]))' "$job")" \
   $("${PYTHON:-python3}" -c 'import json,sys; j=json.loads(sys.argv[1]); print(j["ca"],j["cb"],j["shape"])' "$job") | tee "$out.solve.log"
grep '^{' "$out.solve.log" > "$out.solve.json"
"${PYTHON:-python3}" -c 'import json,sys; sys.exit(0 if json.load(open(sys.argv[1]))["result"]=="UNSAT" else "expected UNSAT")' "$out.solve.json"
bash "$ROOT/check_lrat.sh" "$out"
