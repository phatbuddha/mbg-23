"""Drop-in replacement for scipy.optimize.milp that saves the exact model instead of solving it."""
import os, numpy as np, scipy.sparse as sp
_k = [0]
class _R:
    status = -1; x = None; fun = None; message = "exported"
def milp(c, constraints, integrality, bounds, options=None):
    A = sp.csr_matrix(constraints.A)
    tag = os.environ.get("XTAG", "m")
    path = os.path.join(os.environ.get("XDIR", "ilpx"), "%s_%04d.npz" % (tag, _k[0]))
    np.savez_compressed(path, data=A.data, indices=A.indices, indptr=A.indptr, shape=A.shape,
                        lo=np.asarray(constraints.lb, float), hi=np.asarray(constraints.ub, float),
                        lb=np.asarray(bounds.lb, float) * np.ones(A.shape[1]), ub=np.asarray(bounds.ub, float) * np.ones(A.shape[1]),
                        integ=np.asarray(integrality), c=np.asarray(c))
    _k[0] += 1
    return _R()
