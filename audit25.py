import json, numpy as np
import treeilp
from scipy.optimize import milp
from enc3 import shapes
SH = shapes(23, 5)
orig = treeilp.milp
log = []
def wrapped(**kw):
    kw["options"] = {"time_limit": 900}
    r = orig(**kw)
    log.append((r.status, getattr(r, "mip_dual_bound", None), r.fun))
    return r
treeilp.milp = wrapped
out = {}
for ca, cb in [(4, 3), (4, 4), (5, 3)]:
    vals, bad = [], []
    for k, sh in enumerate(SH):
        log.clear()
        r = treeilp.solve(23, 32, sh, ca, cb)
        st, dual, fun = log[-1]
        if st == 0: vals.append(23 - int(round(fun)))
        elif st == 2: pass
        else: bad.append((k, st, dual))
    out[f"{ca},{cb}"] = dict(max_n2=max(vals) if vals else None, not_proven=bad, feasible_shapes=len(vals))
    print(ca, cb, out[f"{ca},{cb}"], flush=True)
json.dump(out, open("audit25.json", "w"))
