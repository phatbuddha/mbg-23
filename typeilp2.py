"""Discharging integer program: no broadcast graph with n vertices, T = ceil(log2 n) rounds, m edges?

Notation.  Degree classes 2, 3, 4, 5 (5 means 'at least 5').  A vertex is 'weak' if it has degree 2,
'strong' otherwise.  Every fact below is a valid upper bound in the telephone model.

 (F1) f(d, r) = 1 + sum_{j=1..min(d-1, T-r)} 2^(T-r-j) bounds the subtree of a degree-d vertex informed
      in round r (it calls at most d-1 others, in distinct later rounds; a child informed in round r'
      has a subtree of at most 2^(T-r')).
 (F2) Source condition: from z, at most 1 + max_{injective round assignment} sum f(deg w, r) are informed.
 (F3) A degree-2 vertex x calls its neighbours a, b in rounds 1 and 2 (in some order), and
      n - 1 = |T_a| + |T_b| with |T_a| <= g(a, 1), |T_b| <= g(b, 2), g as F1/F2 with x removed from a's
      neighbourhood, and with refinement F4.
 (F4) A strong vertex w informed in round 2 by a strong parent has subtree 2^(T-2) only if 'full2(w)':
      1 + best(neighbours of w minus its weakest strong neighbour, rounds 3..T) >= 2^(T-2).  Otherwise
      its subtree is at most 2^(T-2) - 1.  Each strong type records f8 = number of full2 strong neighbours.
 (F5) Prop 2.5 (Lu-Zhang, re-verified exactly by treeilp.py over all tree shapes): a degree-2 vertex with
      neighbour classes {3,4} forces n2 <= 11; {4,4} or {3,5} force n2 <= 12.  (Only used for n=23, m=32.)
 Counting: 23 vertices, degree sum 2m, edges between classes counted consistently from both sides,
 edges inside a class even, a vertex has at most n_k - 1 neighbours inside its own class k,
 strong-to-full2 edges counted consistently from both sides.
Degrees above DMAX: sum_{i>=4}(i-3) n_i <= 8 (from alpha(z) <= deg(z)-1, see notes), so deg <= 11.
"""
import itertools, sys
import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

n = int(sys.argv[1]) if len(sys.argv) > 1 else 23
m = int(sys.argv[2]) if len(sys.argv) > 2 else 32
DMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 11
USE_P25 = (n, m) == (23, 32)
T = (n - 1).bit_length()
CL = [2, 3, 4, 5]
cls = lambda d: min(d, 5)


def f(d, r):
    return 1 + sum(2 ** (T - r - j) for j in range(1, min(d - 1, T - r) + 1))


def best_fast(nbrs, r0):
    rounds = list(range(r0, T + 1))
    s = sorted(nbrs, reverse=True)[:len(rounds)]
    return sum(f(c, r) for c, r in zip(s, rounds))


def best_brute(nbrs, r0):
    rounds = list(range(r0, T + 1)); b = 0
    for k in range(0, min(len(nbrs), len(rounds)) + 1):
        for ch in set(itertools.permutations(nbrs, k)):
            for rs in itertools.combinations(rounds, k):
                b = max(b, sum(f(c, r) for c, r in zip(ch, rs)))
    return b


for d in range(1, 7):
    for nb in itertools.combinations_with_replacement(CL, d):
        for r0 in (1, 2, 3):
            assert best_brute(list(nb), r0) == best_fast(list(nb), r0)


def nbl(c):
    return [k for k in CL for _ in range(c[k])]


def full2(d, c):
    nb = nbl(c)
    strong = sorted(k for k in nb if k != 2)
    if not strong: return False
    nb.remove(strong[0])
    return 1 + best_fast(nb, 3) >= 2 ** (T - 2)


def g(t, r):
    d, c, f8 = t
    nb = nbl(c); nb.remove(2)
    rounds = list(range(r + 1, T + 1)); bestv = 0
    for k in range(0, min(len(nb), len(rounds)) + 1):
        for ch in set(itertools.permutations(nb, k)):
            for rs in itertools.combinations(rounds, k):
                tot, used8 = 0, 0
                for cc, rr in zip(ch, rs):
                    v = f(cc, rr)
                    if rr == 2 and cc != 2:
                        if used8 < f8: used8 += 1
                        else: v = min(v, 2 ** (T - 2) - 1)
                    tot += v
                bestv = max(bestv, tot)
    return 1 + bestv


types = []
for d in range(2, DMAX + 1):
    for comp in itertools.product(range(d + 1), repeat=4):
        if sum(comp) != d: continue
        c = dict(zip(CL, comp))
        if d == 2 and c[2] > 0: continue
        if 1 + best_fast(nbl(c), 1) < n: continue          # F2
        if d == 2:
            types.append((d, c, 0))
        else:
            for f8 in range(0, d - c[2] + 1):
                types.append((d, c, f8))
NT = len(types)
FULL2 = [t[0] >= 3 and full2(t[0], t[1]) for t in types]

V = {}
def var(k):
    if k not in V: V[k] = len(V)
    return V[k]
for i in range(NT): var(("N", i))
G1, G2 = {}, {}
for i, t in enumerate(types):
    if t[0] >= 3 and t[1][2] >= 1:
        G1[i] = g(t, 1); G2[i] = g(t, 2)
        var(("R1", i)); var(("R2", i))
pq = [(p, q) for p in sorted(set(G1.values())) for q in sorted(set(G2.values())) if p + q >= n - 1]
for p, q in pq: var(("M", p, q))
for k in CL: var(("K", k))
J = {}
for i, t in enumerate(types):
    k = cls(t[0])
    if t[1][k] > 0: var(("J", i)); J[i] = k
CAP = {(3, 4): 11, (4, 4): 12, (3, 5): 12} if USE_P25 else {}
IND = []
for i, t in enumerate(types):
    if t[0] == 2:
        nb = tuple(sorted(nbl(t[1])))
        if nb in CAP: IND.append((i, CAP[nb])); var(("I", i))
for k in CL: var(("n", k))
nv = len(V)

R, C, D, lo, hi = [], [], [], [], []
def row(co, a, b):
    r = len(lo)
    for k, x in co.items():
        if x: R.append(r); C.append(V[k]); D.append(x)
    lo.append(a); hi.append(b)

allN = {("N", i): 1 for i in range(NT)}
for k in CL:
    co = {("N", i): 1 for i, t in enumerate(types) if cls(t[0]) == k}
    co[("n", k)] = -1
    row(co, 0, 0)
n2 = {("n", 2): 1}
row(allN, n, n)
row({("N", i): t[0] for i, t in enumerate(types)}, 2 * m, 2 * m)
for a_, b_ in itertools.combinations(CL, 2):
    co = {}
    for i, t in enumerate(types):
        if cls(t[0]) == a_: co[("N", i)] = co.get(("N", i), 0) + t[1][b_]
        if cls(t[0]) == b_: co[("N", i)] = co.get(("N", i), 0) - t[1][a_]
    row(co, 0, 0)
for k in CL:
    co = {("N", i): t[1][k] for i, t in enumerate(types) if cls(t[0]) == k}
    co[("K", k)] = -2
    row(co, 0, 0)
for i, k in J.items():
    row({("N", i): 1, ("J", i): -n}, -np.inf, 0)
    row({("n", k): 1, ("J", i): -(types[i][1][k] + 1)}, 0, np.inf)
co = {}
for i, t in enumerate(types):
    if t[0] >= 3:
        co[("N", i)] = t[2] - (t[0] - t[1][2] if FULL2[i] else 0)
row(co, 0, 0)
for i in G1:
    row({("R1", i): 1, ("R2", i): 1, ("N", i): -types[i][1][2]}, 0, 0)
row({**{("R1", i): 1 for i in G1}, **{k: -1 for k in n2}}, 0, 0)
row({**{("R2", i): 1 for i in G1}, **{k: -1 for k in n2}}, 0, 0)
for p in set(G1.values()):
    co = {("R1", i): 1 for i in G1 if G1[i] == p}
    for (pp, q) in pq:
        if pp == p: co[("M", pp, q)] = -1
    row(co, 0, 0)
for q in set(G2.values()):
    co = {("R2", i): 1 for i in G1 if G2[i] == q}
    for (p, qq) in pq:
        if qq == q: co[("M", p, qq)] = -1
    row(co, 0, 0)
for i, cap in IND:
    row({("N", i): 1, ("I", i): -n}, -np.inf, 0)
    row({**n2, ("I", i): n - cap}, -np.inf, n)

import os, json as _json
if os.environ.get("DEGVEC"):
    dv = {int(k): v for k, v in _json.loads(os.environ["DEGVEC"]).items()}
    for d in range(2, DMAX + 1):
        row({("N", i): 1 for i, t in enumerate(types) if t[0] == d}, dv.get(d, 0), dv.get(d, 0))
A = sp.csr_matrix((D, (R, C)), shape=(len(lo), nv))
ub = np.full(nv, np.inf)
for k, j in V.items():
    if k[0] in ("J", "I"): ub[j] = 1
print(f"n={n} m={m} T={T} types={NT} vars={nv} rows={len(lo)} prop2.5={'on' if USE_P25 else 'off'}", flush=True)
res = milp(c=np.zeros(nv), constraints=LinearConstraint(A, lo, hi), integrality=np.ones(nv),
           bounds=Bounds(0, ub), options={"time_limit": float(sys.argv[4]) if len(sys.argv) > 4 else 1200})
print("status:", res.status, res.message, flush=True)
if res.x is not None:
    x = np.round(res.x).astype(int); inv = {v: k for k, v in V.items()}
    deg = {}
    for j in np.nonzero(x)[0]:
        k = inv[j]
        if k[0] == "N":
            t = types[k[1]]; deg[t[0]] = deg.get(t[0], 0) + x[j]
            print("  N", t[0], t[1], "f8=%d" % t[2], "full2" if FULL2[k[1]] else "", x[j])
        elif k[0] in ("R1", "R2"): print(" ", k[0], types[k[1]], "g1/g2 =", G1[k[1]], G2[k[1]], x[j])
        elif k[0] == "M": print(" ", k, x[j])
    print("degree counts:", dict(sorted(deg.items())))
