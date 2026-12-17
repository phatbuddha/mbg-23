"""Independent cross-check: original full-SAT encoding (enc2: every source's schedule encoded, lex symmetry
breaking, no tree fixing, no type program) plus an exact degree-vector constraint.
usage: crosscheck.py n m VECJSON  -> prints SAT/UNSAT"""
import sys, json, time
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
import enc2
from enc import decode_edges
from bc import is_broadcast
n, m = int(sys.argv[1]), int(sys.argv[2]); DV = {int(k): v for k, v in json.loads(sys.argv[3]).items()}
cnf, pool, E = enc2.encode(n, m)
KM = max(DV) + 1
# full-equivalence unary degree counters
D = {}
for v in range(n):
    xs = [E(u, v) for u in range(n) if u != v]
    prev = [None] * (KM + 1)
    for i, x in enumerate(xs):
        cur = [None] * (KM + 1)
        for k in range(1, KM + 1):
            a = prev[k]; b = prev[k - 1] if k > 1 else True
            if a is None and b is None: continue
            y = pool.id(("cc", v, i, k)); cur[k] = y
            if a is not None: cnf.append([-a, y])
            if b is True: cnf.append([-x, y])
            elif b is not None: cnf.append([-x, -b, y])
            cl = [-y] + ([a] if a is not None else [])
            cnf.append(cl + [x])
            if b is not True and b is not None: cnf.append(cl + [b])
        prev = cur
    D[v] = prev
for v in range(n):
    if D[v][KM] is not None: cnf.append([-D[v][KM]])
for k in range(3, KM + 1):
    lits = [D[v][k] for v in range(n) if D[v][k] is not None]
    cnf.extend(CardEnc.equals(lits, sum(c for d, c in DV.items() if d >= k), vpool=pool, encoding=EncType.totalizer).clauses)
t0 = time.time()
with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
    r = s.solve()
    if r:
        ed = decode_edges(s.get_model(), n, E); assert is_broadcast(n, ed) and len(ed) == m
print(json.dumps(dict(vec=DV, result="SAT" if r else "UNSAT", secs=round(time.time() - t0, 1))), flush=True)
