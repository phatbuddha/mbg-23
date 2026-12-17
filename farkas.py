"""Exact infeasibility certificates for  lo <= A x <= hi,  lb <= x <= ub  (A, bounds integral).

Certificate: rational multipliers u_r >= 0 (on rows with finite lo) and v_r >= 0 (rows with finite hi).
For any feasible x:  (u - v)^T A x  >=  u.lo - v.hi  =: L.
With g = A^T (u - v):  g.x <= sum_j max(g_j lb_j, g_j ub_j) =: R  (needs g_j <= 0 where ub_j = inf).
If R < L, no real x satisfies the system, so in particular no integer x does.

find(...)   : LP (HiGHS, floating point) proposes (u, v); they are rounded to fractions.
verify(...) : exact rational arithmetic only; this is the part that has to be trusted.
"""
import numpy as np, scipy.sparse as sp
from fractions import Fraction as Fr
from scipy.optimize import linprog


def load(path):
    z = np.load(path)
    A = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
    return A, z["lo"], z["hi"], z["lb"].astype(float), z["ub"].astype(float)


def verify(A, lo, hi, lb, ub, u, v):
    """u, v: dicts row -> Fraction (>= 0). Returns (ok, L, R) computed exactly."""
    A = sp.csr_matrix(A)
    g = {}
    L = Fr(0)
    for r, w in u.items():
        assert w >= 0 and np.isfinite(lo[r])
        L += w * int(round(lo[r]))
        for k in range(A.indptr[r], A.indptr[r + 1]):
            j = int(A.indices[k]); g[j] = g.get(j, Fr(0)) + w * int(round(A.data[k]))
    for r, w in v.items():
        assert w >= 0 and np.isfinite(hi[r])
        L -= w * int(round(hi[r]))
        for k in range(A.indptr[r], A.indptr[r + 1]):
            j = int(A.indices[k]); g[j] = g.get(j, Fr(0)) - w * int(round(A.data[k]))
    R = Fr(0)
    for j, gj in g.items():
        if gj > 0:
            if not np.isfinite(ub[j]): return False, L, None
            R += gj * int(round(ub[j]))
        elif gj < 0:
            R += gj * int(round(lb[j]))
    return R < L, L, R


def find(A, lo, hi, lb, ub, maxden=10 ** 6):
    A = sp.csr_matrix(A); m, n = A.shape
    rl = [r for r in range(m) if np.isfinite(lo[r])]
    rh = [r for r in range(m) if np.isfinite(hi[r])]
    nu, nvv = len(rl), len(rh)
    # variables: u (nu), v (nvv), p (n), q (n)  with  p - q = A^T u - A^T v ; maximise  u.lo - v.hi - p.ub + q.lb
    finite_ub = np.isfinite(ub)
    AT = A.T.tocsr()
    Au = AT[:, rl]; Av = AT[:, rh]
    I = sp.identity(n, format="csr")
    Aeq = sp.hstack([Au, -Av, -I, I]).tocsr()
    beq = np.zeros(n)
    c = np.concatenate([-lo[rl], hi[rh], np.where(finite_ub, ub, 0.0), -lb])
    bounds = [(0, None)] * (nu + nvv) + [(0, None if f else 0) for f in finite_ub] + [(0, None)] * n
    Aub = sp.hstack([sp.csr_matrix(np.ones((1, nu + nvv))), sp.csr_matrix((1, 2 * n))])
    res = linprog(c, A_ub=Aub, b_ub=[1.0], A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
    if res.status != 0 or -res.fun <= 1e-9:
        return None
    x = res.x
    u = {rl[i]: Fr(x[i]).limit_denominator(maxden) for i in range(nu) if x[i] > 1e-12}
    v = {rh[i]: Fr(x[nu + i]).limit_denominator(maxden) for i in range(nvv) if x[nu + i] > 1e-12}
    return u, v
