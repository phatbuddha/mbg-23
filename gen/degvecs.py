from pathlib import Path
import sys as _s
_REPO_ROOT = Path(__file__).resolve().parents[1]
_s.path.insert(0, str(_REPO_ROOT))
"""All degree vectors (n_2, n_3, ..., n_DMAX) with min degree 2, n vertices, degree sum 2m.
No other filtering: every vector goes to the type program.  DMAX = 2 + (2m - 2n) (trivial)."""
import json, sys, os
n, m = int(sys.argv[1]), int(sys.argv[2])
ex = 2 * m - 2 * n; DMAX = 2 + ex
vecs = []
def rec(d, cur, used, cnt):
    if d > DMAX:
        if used == ex and cnt <= n:
            v = {str(k): c for k, c in cur.items() if c}; v["2"] = n - cnt
            if v["2"] == 0: del v["2"]
            vecs.append(v)
        return
    k = 0
    while used + k * (d - 2) <= ex and cnt + k <= n:
        cur[d] = k; rec(d + 1, cur, used + k * (d - 2), cnt + k); k += 1
    cur.pop(d, None)
rec(3, {}, 0, 0)
json.dump(vecs, open(os.environ.get("P", "") + "degvecs.json", "w"))
print(len(vecs), "degree vectors, DMAX", DMAX)
