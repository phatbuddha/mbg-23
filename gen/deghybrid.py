from pathlib import Path
import sys as _s
_REPO_ROOT = Path(__file__).resolve().parents[1]
_s.path.insert(0, str(_REPO_ROOT))
import os as _os
P = _os.environ.get('P', '')
"""Graph-level refutation of one degree vector.
usage: deghybrid.py '{"2":11,"3":8,"4":2,"5":2}' lo hi
Vertex 0 has degree 2 with a fixed broadcast tree of shape SH[k] (all 66 shapes).  Exact degree counts,
min-degree 2, the degree-2 lemma, plus lazily added full binomial-labelling encodings for every source
that fails in a candidate graph.  UNSAT for all shapes => degree vector impossible."""
import sys, json, time
DV = {int(k): v for k, v in json.loads(sys.argv[1]).items()}
lo_, hi_ = int(sys.argv[2]), int(sys.argv[3])
sys.argv = ['x', _os.environ.get('NN', '23'), _os.environ.get('MM', '32'), '0', '0']
exec(open(_REPO_ROOT / "lazy2.py").read())
from enc2 import par as _par
_src = open(_REPO_ROOT / "lazy2.py").read()
code = "def base_solver_D" + _src.split("def base_solver")[1].split("def lemma_thresholds")[0]
code = code.replace("KMAX = 5", "KMAX = %d" % (max(DV) + 1)).replace("    return S, tree\n", "    return S, tree, D, pool\n")
exec(code)


def add_source(S, pool, s):
    Sz = 1 << T
    others = [v for v in range(n) if v != s]
    L = lambda v, x: pool.id(("L", s, v, x))
    O = lambda x: pool.id(("O", s, x))
    for v in others:
        for c in CardEnc.equals([L(v, x) for x in range(1, Sz)], 1, vpool=pool, encoding=EncType.seqcounter).clauses: S.add_clause(c)
    for x in range(1, Sz):
        for c in CardEnc.atmost([L(v, x) for v in others], 1, vpool=pool, encoding=EncType.seqcounter).clauses: S.add_clause(c)
        y = _par(x)
        S.add_clause([-O(x)] + [L(v, x) for v in others])
        for v in others: S.add_clause([-L(v, x), O(x)])
        if y: S.add_clause([-O(x), O(y)])
        for v in others:
            if y == 0: S.add_clause([-L(v, x), EID[tuple(sorted((s, v)))]])
            else:
                for u in others:
                    if u != v: S.add_clause([-L(v, x), -L(u, y), EID[tuple(sorted((u, v)))]])
    for c in CardEnc.equals([O(x) for x in range(1, Sz)], n - 1, vpool=pool, encoding=EncType.totalizer).clauses: S.add_clause(c)


KM = max(DV) + 1
for k in range(lo_, min(hi_, len(SH))):
    t0 = time.time()
    S, tree, D, pool = base_solver_D(SH[k])
    for v in range(n): S.add_clause([-D[v][KM]])                 # max degree
    for d in range(2, KM):
        ind = []
        for v in range(n):
            e = pool.id(("isdeg", v, d)); ind.append(e)
            # e <-> D[v][d] & ~D[v][d+1]   (D[v][2] is true by min degree)
            hiD = D[v][d + 1]
            S.add_clause([-e, -hiD])
            if d > 2: S.add_clause([-e, D[v][d]]); S.add_clause([e, -D[v][d], hiD])
            else: S.add_clause([e, hiD])
        for c in CardEnc.equals(ind, DV.get(d, 0), vpool=pool, encoding=EncType.totalizer).clauses: S.add_clause(c)
    pool2 = IDPool(start_from=10_000_000)
    encoded, iters, found = [], 0, None
    while S.solve():
        iters += 1
        mdl = S.get_model()
        E = [p for p in PAIRS if mdl[EID[p] - 1] > 0]
        adj = adj_of(n, E)
        failing = [s for s in range(n) if not ok(adj, s)]
        if not failing: found = E; break
        # encode the failing source of lowest degree first (most constrained)
        dg = [0] * n
        for u, v in E: dg[u] += 1; dg[v] += 1
        s = min(failing, key=lambda v: (dg[v], v))
        assert s not in encoded
        add_source(S, pool2, s); encoded.append(s)
    rec = dict(vec=DV, shape=k, result="SAT" if found else "UNSAT", iters=iters, encoded=encoded,
               secs=round(time.time() - t0, 1))
    if found: rec["edges"] = found
    print(json.dumps(rec), flush=True)
    with open("deghybrid.jsonl", "a") as f: f.write(json.dumps(rec) + "\n")
