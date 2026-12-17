"""Lazy-cut search: does a broadcast graph with n vertices, m edges exist?
Case split as in enc3 (vertex 0 has degree 2; its broadcast tree, of a given shape, is fixed).
SAT over edge variables only; broadcast is enforced by cuts:
   if source s cannot broadcast in a graph H, then every broadcast graph has an edge outside H.
H is grown greedily from the candidate graph while s still fails, so cuts are short.
Cuts are facts about labelled graphs, so they are reused across shapes.
usage: lazy.py n m [shape_from shape_to]"""
import sys, time, json, random, itertools, ctypes
from pysat.solvers import Solver
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from enc2 import par
from enc3 import shapes
from bc import _lib, adj_of

n, m = int(sys.argv[1]), int(sys.argv[2])
T = (n - 1).bit_length()
assert 2 * m < 3 * n
SH = shapes(n, T)
lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0
hi = int(sys.argv[4]) if len(sys.argv) > 4 else len(SH)
PAIRS = list(itertools.combinations(range(n), 2))
EID = {p: i + 1 for i, p in enumerate(PAIRS)}
rng = random.Random(12345)
cutfile = f"cuts_{n}.txt"


def ok(adj, s):
    return _lib.bc_ok(n, adj, s, T)


_lib.bc_ok_lim.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_uint32), ctypes.c_int, ctypes.c_int, ctypes.c_long]
LIMIT = 20000


def grow_fail(edges, s):
    """maximal superset H of edges (in a random order) with s still failing"""
    H = set(edges)
    adj = adj_of(n, H)
    rest = [p for p in PAIRS if p not in H]
    rng.shuffle(rest)
    for (u, v) in rest:
        adj[u] |= 1 << v; adj[v] |= 1 << u
        if _lib.bc_ok_lim(n, adj, s, T, LIMIT) != 0:
            adj[u] &= ~(1 << v); adj[v] &= ~(1 << u)
        else:
            H.add((u, v))
    return H


def base_solver(shape):
    pool = IDPool(start_from=len(PAIRS) + 1)
    S = Solver(name="cadical195")
    idx = {x: i for i, x in enumerate(shape)}
    tree = {tuple(sorted((idx[x], idx[par(x)]))) for x in shape if x}
    for e in tree: S.add_clause([EID[e]])
    for j in range(1, n):
        if (0, j) not in tree: S.add_clause([-EID[(0, j)]])
    for c in CardEnc.equals([EID[p] for p in PAIRS], m, vpool=pool, encoding=EncType.totalizer).clauses:
        S.add_clause(c)
    for v in range(n):
        lits = [EID[tuple(sorted((u, v)))] for u in range(n) if u != v]
        for c in CardEnc.atleast(lits, 2, vpool=pool, encoding=EncType.seqcounter).clauses:
            S.add_clause(c)
    # unary degree counters with full equivalence: D[v][k] <-> deg(v) >= k, k = 1..KMAX
    KMAX = 5
    D = {}
    for v in range(n):
        xs = [EID[tuple(sorted((u, v)))] for u in range(n) if u != v]
        prev = [None] * (KMAX + 1)  # prev[k] literal for prefix (None: false for k>=1)
        for i, x in enumerate(xs):
            cur = [None] * (KMAX + 1)
            for k in range(1, KMAX + 1):
                a = prev[k]; b = prev[k - 1] if k > 1 else True
                if b is None and a is None: continue
                y = pool.id(("cnt", v, i, k)); cur[k] = y
                # y <-> a or (x and b)
                if a is not None: S.add_clause([-a, y])
                if b is True: S.add_clause([-x, y])
                elif b is not None: S.add_clause([-x, -b, y])
                cl = [-y]
                if a is not None: cl.append(a)
                S.add_clause(cl + [x])
                if b is not True and b is not None:
                    S.add_clause(cl + [b])
            prev = cur
        D[v] = prev
    ca, cb = LEMMA
    for v in range(n):
        eq2 = -D[v][3]  # given deg >= 2
        nb = [u for u in range(n) if u != v]
        ys = []
        for u in nb:
            e = EID[tuple(sorted((u, v)))]
            if cb + 1 >= 3: S.add_clause([-eq2, -e, D[u][cb + 1]])
            y = pool.id(("hi", v, u)); ys.append(y)
            S.add_clause([-y, e]); S.add_clause([-y, D[u][ca + 1]])
        S.add_clause([-eq2] + ys)
    return S, tree


def lemma_thresholds():
    def need(target, sizes):
        tot, c = 1, 0
        for z in sizes:
            if tot >= target: break
            tot += z; c += 1
        assert tot >= target
        return c
    ca = need(n - 1 - 2 ** (T - 2), [2 ** (T - 1 - j) for j in range(1, T)])
    cb = need(n - 1 - 2 ** (T - 1), [2 ** (T - 2 - j) for j in range(1, T - 1)])
    return ca, cb


LEMMA = lemma_thresholds()
print("deg-2 lemma: round-1 neighbour degree >=", LEMMA[0] + 1, ", both neighbours >=", LEMMA[1] + 1, flush=True)


# shared cut store
cuts = []
try:
    for line in open(cutfile):
        cuts.append(list(map(int, line.split())))
except FileNotFoundError:
    pass
cf = open(cutfile, "a")

for k in range(lo, min(hi, len(SH))):
    t0 = time.time()
    S, tree = base_solver(SH[k])
    for c in cuts: S.add_clause(c)
    iters, newcuts, found = 0, 0, None
    while S.solve():
        iters += 1
        model = S.get_model()
        E = [p for p in PAIRS if model[EID[p] - 1] > 0]
        adj = adj_of(n, E)
        failing = [s for s in range(n) if not ok(adj, s)]
        if not failing:
            found = E
            break
        for s in failing[:3]:
            H = grow_fail(E, s)
            cl = [EID[p] for p in PAIRS if p not in H]
            S.add_clause(cl); cuts.append(cl); newcuts += 1
            cf.write(" ".join(map(str, cl)) + "\n")
        cf.flush()
    rec = dict(n=n, m=m, shape=k, result="SAT" if found else "UNSAT", iters=iters, newcuts=newcuts,
               totalcuts=len(cuts), secs=round(time.time() - t0, 1))
    if found: rec["edges"] = found
    print(json.dumps(rec), flush=True)
    with open(f"lazy_{n}_{m}.jsonl", "a") as f: f.write(json.dumps(rec) + "\n")
    S.delete()
