from pathlib import Path
import sys as _s
_REPO_ROOT = Path(__file__).resolve().parent
_s.path.insert(0, str(_REPO_ROOT))
"""Validate the tree-fixing route (the same base solver and lazy schedule encodings as the proof)
on known values of B(n).  usage: validate.py n m
For every tree shape of a degree-2 vertex x (vertex 0): base = fixed tree, x has no other edges, exactly m edges,
min degree 2, degree-2 lemma; then repeatedly solve, check the candidate exactly, and add full schedule encodings for
failing sources.  Prints SAT (with a checked graph) at the first satisfiable shape, else UNSAT for all shapes."""
import sys, json, time
n_, m_ = sys.argv[1], sys.argv[2]
sys.argv = ['x', n_, m_, '0', '0']
exec(open(_REPO_ROOT / "lazy2.py").read())
assert 1 + 2 ** (T - 1) < n, "a degree-2 source could use one neighbour only; route not valid"
src_dh = open(_REPO_ROOT / "deghybrid.py").read()
exec("def add_source" + src_dh.split("def add_source")[1].split("\n\nKM =")[0])
from bc import is_broadcast
from enc2 import par as _par
t0 = time.time()
res, enc_max = "UNSAT", 0
for k, sh in enumerate(SH):
    S, tree = base_solver(sh)
    pool2 = IDPool(start_from=10_000_000)
    encoded = []
    while S.solve():
        mdl = S.get_model()
        E = [p for p in PAIRS if mdl[EID[p] - 1] > 0]
        adj = adj_of(n, E)
        failing = [s for s in range(n) if not ok(adj, s)]
        if not failing:
            assert is_broadcast(n, E) and len(E) == m
            res = "SAT"; break
        dg = [0] * n
        for u, v in E: dg[u] += 1; dg[v] += 1
        for s in sorted(failing, key=lambda v: (dg[v], v))[:2]:
            add_source(S, pool2, s); encoded.append(s)
    enc_max = max(enc_max, len(encoded))
    S.delete()
    if res == "SAT":
        break
print(json.dumps(dict(n=n, m=m, shapes=len(SH), shapes_tried=k + 1, result=res, max_sources=enc_max,
                      secs=round(time.time() - t0, 1))), flush=True)
