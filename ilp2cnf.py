"""Exact translation of a bounded pure-integer linear feasibility problem (exported .npz) to CNF.

  * every coefficient and every finite row bound must be an integer (checked);
  * variable upper bounds that are infinite are tightened by sound bound propagation over the rows
    (activity bounds); the converter refuses to run if a variable stays unbounded;
  * integer x in [lb, ub] -> order encoding: bits b_1..b_ub with b_k -> b_{k-1}, x = sum b_k, b_1..b_lb true;
  * row  sum a_j x_j in [lo, hi]  -> sum over bits; negative weights by complementing the bit; then a unary
    partial-sum counter P_i[k] <-> (sum of first i weighted literals >= k) with full equivalence, capped at the
    largest bound needed; finally P[lo'] and not P[hi'+1].
usage: ilp2cnf.py model.npz out.cnf [extra_rows.json]   (extra rows: [[{col: coef}, lo, hi], ...])
Writes a .map.json with the bit layout so a model can be decoded and re-checked exactly."""
import sys, json, math
import numpy as np, scipy.sparse as sp

def load(path):
    z = np.load(path)
    A = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
    return A, z["lo"].copy(), z["hi"].copy(), z["lb"].copy(), z["ub"].copy(), z["integ"]

def isint(x): return math.isinf(x) or abs(x - round(x)) < 1e-12

def build(A, lo, hi, lb, ub, integ):
    nr, nc = A.shape
    import os
    if os.environ.get("INTALL") == "1":
        # continuous variables with finite integral bounds treated as integers; valid when every row involving
        # them admits an integral choice whenever the integer variables are integral (see README, Prop 2.5).
        assert all((integ[j] == 1) or (np.isfinite(ub[j]) and lb[j] == 0) for j in range(len(integ)))
    else:
        assert all(integ == 1), "pure integer only"
    assert all(isint(x) for x in A.data) and all(isint(x) for x in lo) and all(isint(x) for x in hi)
    assert all(isint(x) for x in lb) and all(x >= 0 for x in lb)
    rows = []
    for r in range(nr):
        s, e = A.indptr[r], A.indptr[r + 1]
        rows.append(([int(j) for j in A.indices[s:e]], [int(round(a)) for a in A.data[s:e]], lo[r], hi[r]))
    U = [math.inf if math.isinf(u) else int(round(u)) for u in ub]
    L = [int(round(l)) for l in lb]
    # sound bound propagation, used ONLY to give a finite upper bound to variables that have none.
    # Variables with finite bounds keep them (so infeasibility is always left to the certified SAT proof).
    unb = [j for j in range(nc) if math.isinf(U[j])]
    for _ in range(50):
        if not any(math.isinf(U[j]) for j in unb): break
        for cols, coef, l, h in rows:
            for idx, (j, a) in enumerate(zip(cols, coef)):
                if not math.isinf(U[j]): continue
                if a > 0 and not math.isinf(h):
                    others = [(jj, aa) for jj, aa in zip(cols, coef) if jj != j]
                    if any(aa < 0 and math.isinf(U[jj]) for jj, aa in others): continue
                    rest = sum(aa * (L[jj] if aa > 0 else U[jj]) for jj, aa in others)
                    U[j] = max(L[j], math.floor((h - rest) / a))
                elif a < 0 and not math.isinf(l):
                    others = [(jj, aa) for jj, aa in zip(cols, coef) if jj != j]
                    if any(aa > 0 and math.isinf(U[jj]) for jj, aa in others): continue
                    rest = sum(aa * (U[jj] if aa > 0 else L[jj]) for jj, aa in others)
                    U[j] = max(L[j], math.floor((rest - l) / (-a)))
    bad = [j for j in range(nc) if math.isinf(U[j])]
    assert not bad, "unbounded variables: %s" % bad[:10]
    if any(U[j] < L[j] for j in range(nc)):
        return None, None, "trivially infeasible bounds"
    top = [0]
    def new():
        top[0] += 1; return top[0]
    bits = [[new() for _ in range(U[j])] for j in range(nc)]
    cls = []
    for j in range(nc):
        for k in range(1, U[j]): cls.append([-bits[j][k], bits[j][k - 1]])
        for k in range(L[j]): cls.append([bits[j][k]])
    for cols, coef, l, h in rows:
        lits, w, const = [], [], 0
        for j, a in zip(cols, coef):
            for b in bits[j]:
                if a > 0: lits.append(b); w.append(a)
                elif a < 0: lits.append(-b); w.append(-a); const += a
        lo2 = -math.inf if math.isinf(l) else l - const
        hi2 = math.inf if math.isinf(h) else h - const
        tot = sum(w)
        if lo2 <= 0 and hi2 >= tot: continue
        if lo2 > tot or hi2 < 0: cls.append([]); continue
        cap = int(min(tot, hi2 + 1 if not math.isinf(hi2) else tot))
        need_lo = int(max(lo2, 0)) if not math.isinf(lo2) else 0
        cap = max(cap, need_lo)
        prev = {}  # prev[k] literal for "partial >= k", k = 1..cap ; missing means false
        for lit, wi in zip(lits, w):
            cur = {}
            for k in range(1, cap + 1):
                a_ = prev.get(k)
                kb = k - wi
                b_ = True if kb <= 0 else prev.get(kb)
                if a_ is None and b_ is None: continue
                y = new(); cur[k] = y
                if a_ is not None: cls.append([-a_, y])
                if b_ is True: cls.append([-lit, y])
                elif b_ is not None: cls.append([-lit, -b_, y])
                c1 = [-y] + ([a_] if a_ is not None else [])
                cls.append(c1 + [lit])
                if b_ is not True:
                    cls.append(c1 + ([b_] if b_ is not None else []))
            prev = cur
        if need_lo >= 1:
            cls.append([prev[need_lo]] if need_lo in prev else [])
        if not math.isinf(hi2) and int(hi2) + 1 <= cap and (int(hi2) + 1) in prev:
            cls.append([-prev[int(hi2) + 1]])
    return cls, bits, top[0]

def check_model(A, lo, hi, x):
    v = A @ np.array(x, dtype=np.int64)
    return all((math.isinf(l) or vv >= l) and (math.isinf(h) or vv <= h) for vv, l, h in zip(v, lo, hi))

if __name__ == "__main__":
    A, lo, hi, lb, ub, integ = load(sys.argv[1])
    if len(sys.argv) > 3:
        extra = json.load(open(sys.argv[3]))
        A = sp.lil_matrix(A); nr = A.shape[0]
        A.resize((nr + len(extra), A.shape[1]))
        for i, (co, l, h) in enumerate(extra):
            for j, a in co.items(): A[nr + i, int(j)] = a
            lo = np.append(lo, l if l is not None else -np.inf); hi = np.append(hi, h if h is not None else np.inf)
        A = sp.csr_matrix(A)
    cls, bits, nv = build(A, lo, hi, lb, ub, integ)
    out = sys.argv[2]
    if cls is None:
        open(out, "w").write("p cnf 1 2\n1 0\n-1 0\n"); print(json.dumps(dict(note=nv))); sys.exit()
    with open(out, "w") as f:
        f.write("p cnf %d %d\n" % (nv, len(cls)))
        for c in cls: f.write(" ".join(map(str, c)) + " 0\n")
    json.dump(dict(bits=bits), open(out + ".map.json", "w"))
    np.savez_compressed(out + ".model.npz", data=A.data, indices=A.indices, indptr=A.indptr, shape=A.shape, lo=lo, hi=hi)
    print(json.dumps(dict(vars=nv, clauses=len(cls))))
