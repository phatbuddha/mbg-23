#!/usr/bin/env bash
# usage: ilpcert.sh model.npz outprefix [extra_rows.json]
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PYTHON=${PYTHON:-python3}
resolve() { "$PYTHON" -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$1"; }
model="$(resolve "${1:?missing model}")"
out="$(resolve "${2:?missing output prefix}")"
extra=()
if [[ $# -ge 3 ]]; then extra=("$(resolve "$3")"); fi
mkdir -p -- "$(dirname -- "$out")"
for f in "$out.cnf" "$out.drat" "$out.lrat"; do
  [[ ! -e "$f" ]] || { echo "Refusing to overwrite $f; use a fresh output prefix" >&2; exit 1; }
done
cd "$ROOT"
set -- "$model" "$out"
"$PYTHON" ilp2cnf.py "$1" "$2.cnf" "${extra[@]}" > "$2.conv.json"
"${PYTHON:-python3}" - "$2" <<'PY'
import sys, json, numpy as np, scipy.sparse as sp, time
from pysat.formula import CNF
from pysat.solvers import Solver
from ilp2cnf import check_model
p = sys.argv[1]; f = CNF(from_file=p + ".cnf"); t = time.time()
with Solver(name="cadical195", bootstrap_with=f.clauses, with_proof=True) as s:
    r = s.solve()
    if r:
        mdl = set(l for l in s.get_model() if l > 0); bits = json.load(open(p + ".cnf.map.json"))["bits"]
        x = [sum(1 for b in bs if b in mdl) for bs in bits]
        z = np.load(p + ".cnf.model.npz"); A = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
        if not check_model(A, z["lo"], z["hi"], x): sys.exit("invalid SAT witness")
        print("SAT model_checks_exactly=True")
    else:
        open(p + ".drat", "w").write("\n".join(s.get_proof()) + "\n"); print("UNSAT solve_s=%.1f" % (time.time() - t))
PY
if [[ -f "$2.drat" ]]; then
  bash "$ROOT/check_lrat.sh" "$2"
fi
