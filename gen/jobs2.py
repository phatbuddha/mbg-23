from pathlib import Path
import sys as _s
_REPO_ROOT = Path(__file__).resolve().parents[1]
_s.path.insert(0, str(_REPO_ROOT))
import os as _os
P = _os.environ.get('P', '')
import json, sys
sys.argv = ['x', _os.environ.get('NN', '23'), _os.environ.get('MM', '32'), '0', '0']
from enc3 import shapes
from enc2 import par
SH = shapes(int(_os.environ.get('NN', '23')), (int(_os.environ.get('NN', '23')) - 1).bit_length())
def td(shape, lab):
    return sum(1 for x in shape if x and (par(x) == lab or x == lab and False)) + (1 if lab else 0)
surv = json.load(open(P + 'survivors.json'))
ORDER = [(4, 3), (4, 4), (5, 3), (4, 5), (5, 4), (5, 5)]
jobs = []
for v in surv:
    dv = {int(k): c for k, c in v.items()}
    has = {3: dv.get(3, 0) > 0, 4: dv.get(4, 0) > 0, 5: sum(c for d, c in dv.items() if d >= 5) > 0}
    for ca, cb in ORDER:
        if not (has[ca] and has[cb]): continue
        if ca == cb and ca == 4 and dv.get(4, 0) < 2: continue
        if ca == cb and ca == 5 and sum(c for d, c in dv.items() if d >= 5) < 2: continue
        for k, sh in enumerate(SH):
            ta, tb = td(sh, 1), td(sh, 2)
            if ca < 5 and ta > ca: continue
            if cb < 5 and tb > cb: continue
            jobs.append((v, ca, cb, k))
print(len(jobs), "jobs")
json.dump(jobs, open(P + 'jobs2.json', 'w'))
