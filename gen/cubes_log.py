from pathlib import Path
import sys as _s
_REPO_ROOT = Path(__file__).resolve().parents[1]
_s.path.insert(0, str(_REPO_ROOT))
import os as _os
P = _os.environ.get('P', '')
"""Graph-level refutation of one degree vector, case-split on the neighbour classes of x = vertex 0.
Order of neighbour-class pairs of a degree-2 vertex: P1={3,4} < P2={4,4} < P3={3,5} < P4={4,5} < P5={5,5}
(5 means degree >= 5).  WLOG x minimises this pair over all degree-2 vertices.  Case k: x's pair is P_k
with x calling a (label 1) in round 1 and b (label 2) in round 2, classes (ca, cb) given; and no degree-2
vertex has a pair P_j with j < k.
usage: deghybrid2.py VEC ca cb shape   -> appends JSON line to deghybrid2.jsonl"""
import sys, json, time
DV = {int(k): v for k, v in json.loads(sys.argv[1]).items()}
CA, CB, K = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
sys.argv = ['x', _os.environ.get('NN', '23'), _os.environ.get('MM', '32'), '0', '0']
exec(open(_REPO_ROOT / "lazy2.py").read())
from enc2 import par as _par
_src = open(_REPO_ROOT / "lazy2.py").read()
KM = max(DV) + 1
code = "def base_solver_D" + _src.split("def base_solver")[1].split("def lemma_thresholds")[0]
code = code.replace("KMAX = 5", "KMAX = %d" % max(KM, 6)).replace("    return S, tree\n", "    return S, tree, D, pool\n")
exec(code)
src_dh = open(_REPO_ROOT / "gen/deghybrid.py").read()
exec("def add_source" + src_dh.split("def add_source")[1].split("\n\nKM =")[0])

PAIRS_ORDER = [(3, 4), (4, 4), (3, 5), (4, 5), (5, 5)]
mypair = tuple(sorted((CA, CB)))
kcase = PAIRS_ORDER.index(mypair)

t0 = time.time()
shape = SH[K]
S, tree, D, pool = base_solver_D(shape)
for v in range(n): S.add_clause([-D[v][KM]])
for d in range(2, KM):
    ind = []
    for v in range(n):
        e = pool.id(("isdeg", v, d)); ind.append(e)
        hiD = D[v][d + 1]
        S.add_clause([-e, -hiD])
        if d > 2: S.add_clause([-e, D[v][d]]); S.add_clause([e, -D[v][d], hiD])
        else: S.add_clause([e, hiD])
    for c in CardEnc.equals(ind, DV.get(d, 0), vpool=pool, encoding=EncType.totalizer).clauses: S.add_clause(c)

def cls_lit(v, k):
    """literal true iff v is in class k (3: deg 3, 4: deg 4, 5: deg >= 5)"""
    if k == 5: return D[v][5]
    return pool.id(("isdeg", v, k))
# x's neighbours: a = label 1, b = label 2
a, b = shape.index(1), shape.index(2)
S.add_clause([cls_lit(a, CA)]); S.add_clause([cls_lit(b, CB)])
# H[y][k]: y has a neighbour in class k (forced true when such a neighbour exists)
H = {}
for y in range(n):
    for k in (3, 4, 5):
        h = pool.id(("H", y, k)); H[y, k] = h
        zs = []
        for u in range(n):
            if u == y: continue
            e = EID[tuple(sorted((u, y)))]
            S.add_clause([-e, -cls_lit(u, k), h])
            z = pool.id(("Hz", y, u, k)); zs.append(z)
            S.add_clause([-z, e]); S.add_clause([-z, cls_lit(u, k)])
        S.add_clause([-h] + zs)
# also: y has two neighbours in class 4 -> since deg(y)=2 that is "H4 and not H3 and not H5" (both are class 4)
for y in range(n):
    eq2 = -D[y][3]
    for j in range(kcase):
        p, q = PAIRS_ORDER[j]
        if p != q:
            S.add_clause([-eq2, -H[y, p], -H[y, q]])
        else:
            others = [k for k in (3, 4, 5) if k != p]
            # deg-2 vertex whose neighbours are both class p: H[p] true and no other class present
            S.add_clause([-eq2, -H[y, p]] + [H[y, k2] for k2 in others])
pool2 = IDPool(start_from=10_000_000)
import itertools
tree_set = tree
td = [0] * n
for u, v in tree_set: td[u] += 1; td[v] += 1
cand = [v for v in range(1, n) if td[v] <= 2]
n2tot = DV[2]
cubes = [Sx for Sx in itertools.combinations(cand, n2tot - 1)
         if not any(tuple(sorted(p)) in tree_set for p in itertools.combinations(Sx, 2))]
print(f"{len(cubes)} cubes", flush=True)
encoded, found = [], None
for ci, cube in enumerate(cubes):
    tc = time.time()
    assum = [-D[v][3] for v in cube] + [D[v][3] for v in cand if v not in cube]
    it = 0
    while S.solve(assumptions=assum):
        it += 1
        mdl = S.get_model()
        E = [p for p in PAIRS if mdl[EID[p] - 1] > 0]
        adj = adj_of(n, E)
        failing = [s for s in range(n) if not ok(adj, s)]
        if not failing: found = E; break
        dg = [0] * n
        for u, v in E: dg[u] += 1; dg[v] += 1
        for s in sorted(failing, key=lambda v: (dg[v], v))[:2]:
            assert s not in encoded
            add_source(S, pool2, s); encoded.append(s)
    print(json.dumps(dict(cube=ci, V2=cube, result="SAT" if found else "UNSAT", iters=it,
                          encoded_total=len(encoded), encoded=list(encoded), secs=round(time.time() - tc, 1))), flush=True)
    if found:
        print("FOUND", json.dumps(found), flush=True); break
print("DONE", "SAT" if found else "ALL CUBES UNSAT", round(time.time() - t0, 1), "encoded", encoded, flush=True)
json.dump(dict(cubes=cubes, cand=cand, encoded=encoded), open("cube_sources.json", "w"))
