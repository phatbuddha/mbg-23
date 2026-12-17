"""Branch-and-bound infeasibility certificate with exactly verified Farkas leaves.
Tree: each internal node splits one integer variable x_j into x_j <= k | x_j >= k+1 (a partition of the integers).
Each leaf carries Farkas multipliers verified in exact arithmetic under the leaf's bounds.
usage: bnb.py model.npz out.json"""
import sys, json, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from farkas import load, find, verify

A, lo, hi, lb0, ub0 = load(sys.argv[1])
m, n = A.shape
eq = np.isclose(lo, hi); le = (~eq) & np.isfinite(hi); ge = (~eq) & np.isfinite(lo)
Aub = sp.vstack([A[le], -A[ge]]).tocsr(); bub = np.concatenate([hi[le], -lo[ge]])
Aeq = A[eq]; beq = lo[eq]
binary = set(j for j in range(n) if ub0[j] == 1)

def lp(lb, ub):
    r = linprog(np.zeros(n), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                bounds=list(zip(lb, [None if np.isinf(u) else u for u in ub])), method="highs")
    return r

nodes, leaves = [0], []
def solve(lb, ub, depth, path):
    nodes[0] += 1
    if nodes[0] > 20000: raise RuntimeError("node limit")
    r = lp(lb, ub)
    if r.status == 2:
        c = find(A, lo, hi, lb, ub)
        if c is not None:
            ok, L, R = verify(A, lo, hi, lb, ub, *c)
            if ok:
                leaves.append(dict(path=path, u={str(k): str(v) for k, v in c[0].items()},
                                   v={str(k): str(v) for k, v in c[1].items()}))
                return
        x = None
    else:
        x = r.x
    # choose branching variable
    if x is not None:
        frac = [(j, x[j]) for j in range(n) if abs(x[j] - round(x[j])) > 1e-6]
        if not frac:
            xi = [int(round(v)) for v in x]
            val = A @ np.array(xi)
            if all((not np.isfinite(l) or a >= l) and (not np.isfinite(h) or a <= h) for a, l, h in zip(val, lo, hi)):
                raise RuntimeError("INTEGER FEASIBLE POINT FOUND: contradicts infeasibility claim")
            frac = [(j, x[j] + 0.5) for j in range(n) if ub[j] > lb[j]][:1]
        fb = [f for f in frac if f[0] in binary]
        j, val = max(fb or frac, key=lambda f: 0.5 - abs(f[1] - math.floor(f[1]) - 0.5))
    else:
        cand = [j for j in range(n) if ub[j] > lb[j]]
        cb = [j for j in cand if j in binary]
        j = (cb or cand)[0]; val = (lb[j] + (ub[j] if np.isfinite(ub[j]) else lb[j] + 2)) / 2
    k = math.floor(val)
    ub1 = ub.copy(); ub1[j] = k
    lb2 = lb.copy(); lb2[j] = k + 1
    if lb[j] <= k: solve(lb, ub1, depth + 1, path + [[int(j), "<=", int(k)]])
    if not (np.isfinite(ub[j]) and k + 1 > ub[j]): solve(lb2, ub, depth + 1, path + [[int(j), ">=", int(k + 1)]])

solve(lb0.copy(), ub0.copy(), 0, [])
json.dump(dict(model=sys.argv[1], nodes=nodes[0], leaves=leaves), open(sys.argv[2], "w"))
print(json.dumps(dict(model=sys.argv[1], nodes=nodes[0], leaves=len(leaves))))
