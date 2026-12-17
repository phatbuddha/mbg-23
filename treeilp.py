"""Per-tree ILP (Prop 2.5 check): x = vertex 0 has degree 2 and broadcast tree of a given shape.
Maximise n2 = #degree-2 vertices over all ways to add the remaining m-22 edges, subject to:
  min degree 2; V2 independent; each degree-2 vertex has a neighbour of degree >= 4 (and both >= 3,
  implied by independence); alpha(v) <= deg(v) - 1 for every v.  Optionally fix degree classes of
  a = label-1 vertex and b = label-2 vertex.  All constraints are proven necessary conditions."""
import itertools, sys, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from enc2 import par
from enc3 import shapes

def solve(n, m, shape, ca=None, cb=None, extra_rows=None, debug=False):
    idx = {x: i for i, x in enumerate(shape)}
    tree = {tuple(sorted((idx[x], idx[par(x)]))) for x in shape if x}
    td = [0] * n
    for u, v in tree: td[u] += 1; td[v] += 1
    ext = [(u, v) for u, v in itertools.combinations(range(1, n), 2) if (u, v) not in tree]
    V = {}
    def var(k):
        if k not in V: V[k] = len(V)
        return V[k]
    for e in ext: var(("y", e))
    for v in range(n): var(("h", v)); var(("q", v))
    for e in ext:
        u, v = e
        var(("r", u, v)); var(("r", v, u)); var(("p", u, v)); var(("p", v, u))
    nv = len(V)
    rows, lo, hi = [], [], []
    def add(co, a, b):
        r = np.zeros(nv)
        for k, c in co.items(): r[V[k]] += c
        rows.append(r); lo.append(a); hi.append(b)
    inc = {v: [e for e in ext if v in e] for v in range(n)}
    tnb = {v: [u for u in range(n) if tuple(sorted((u, v))) in tree] for v in range(n)}
    deg = lambda v: {("y", e): 1 for e in inc[v]}
    add({("y", e): 1 for e in ext}, m - len(tree), m - len(tree))
    BIG = 30
    for v in range(n):
        d = deg(v)
        add(d, 2 - td[v], np.inf)                                  # deg >= 2
        add({**d, ("h", v): -1}, 2 - td[v], np.inf)                # deg >= 2 + h
        add({**d, ("h", v): -BIG}, -np.inf, 2 - td[v])             # deg <= 2 + BIG h
        add({**d, ("q", v): -2}, 2 - td[v], np.inf)                # deg >= 2 + 2q
        add({**d, ("q", v): -BIG}, -np.inf, 3 - td[v])             # deg <= 3 + BIG q
        add({("q", v): 1, ("h", v): -1}, -np.inf, 0)               # q <= h
    # z_v = 1 - h_v
    for u, v in tree:                                              # independence on tree edges
        add({("h", u): -1, ("h", v): -1}, -np.inf, -1)             # (1-hu)+(1-hv) <= 1
    for e in ext:
        u, v = e
        add({("y", e): 1, ("h", u): -1, ("h", v): -1}, -np.inf, 0)  # y + zu + zv <= 2
        for a_, b_ in ((u, v), (v, u)):
            add({("r", a_, b_): 1, ("y", e): -1}, -np.inf, 0)
            add({("r", a_, b_): 1, ("q", b_): -1}, -np.inf, 0)
            add({("p", a_, b_): 1, ("y", e): -1, ("h", b_): 1}, 0, np.inf)   # p >= y + z_b - 1
    for v in range(n):
        # deg-2 v needs a degree>=4 neighbour:  sum q(tree nbrs) + sum r >= z_v = 1 - h_v
        co = {("q", u): 1 for u in tnb[v]}
        for e in inc[v]:
            u = e[0] if e[1] == v else e[1]
            co[("r", v, u)] = 1
        co[("h", v)] = co.get(("h", v), 0) + 1
        add(co, 1, np.inf)
        # alpha(v) <= deg(v) - 1 : sum_{tree nbrs} (1-h_u) + sum p_vu - deg_extra(v) <= td(v) - 1
        co = {}
        for u in tnb[v]: co[("h", u)] = co.get(("h", u), 0) - 1
        for e in inc[v]:
            u = e[0] if e[1] == v else e[1]
            co[("p", v, u)] = co.get(("p", v, u), 0) + 1
            co[("y", e)] = co.get(("y", e), 0) - 1
        add(co, -np.inf, td[v] - 1 - len(tnb[v]))
    a, b = idx[1], idx[2]
    def fixcls(v, c):
        d = deg(v)
        if c == 5: add(d, 5 - td[v], np.inf)
        else: add(d, c - td[v], c - td[v])
    if ca: fixcls(a, ca)
    if cb: fixcls(b, cb)
    add({("h", 0): 1}, 0, 0)   # vertex 0 has degree 2
    if debug: return rows, lo, hi, V, ext, tree
    c = np.zeros(nv)
    for v in range(n): c[V[("h", v)]] = 1      # minimise #non-V2  == maximise n2
    integ = np.zeros(nv); 
    for k in V:
        if k[0] in ("y", "h", "q"): integ[V[k]] = 1
    res = milp(c=c, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=integ,
               bounds=Bounds(0, 1), options={"time_limit": 300})
    if res.status == 2 or res.x is None: return None
    return n - int(round(res.fun)), res.status

if __name__ == "__main__":
    n, m = 23, 32
    SH = shapes(n, 5)
    out = {}
    for ca, cb in [(4, 3), (4, 4), (4, 5), (5, 3), (5, 4), (5, 5)]:
        bestv, arg = -1, None
        for k, sh in enumerate(SH):
            r = solve(n, m, sh, ca, cb)
            if r and r[0] > bestv: bestv, arg = r[0], (k, r[1])
        out[f"{ca},{cb}"] = (bestv, arg)
        print(f"deg(a) class {ca}, deg(b) class {cb}: max n2 = {bestv}  (shape, status) {arg}", flush=True)
    json.dump(out, open("prop25.json", "w"))
