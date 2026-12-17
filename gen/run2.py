from pathlib import Path
import sys as _s
_REPO_ROOT = Path(__file__).resolve().parents[1]
_s.path.insert(0, str(_REPO_ROOT))
import os as _os
P = _os.environ.get('P', '')
import json, subprocess, sys
w, W = int(sys.argv[1]), int(sys.argv[2])
todo = json.load(open(P + 'todo2.json'))
for j, (v, ca, cb, k) in enumerate(todo):
    if j % W != w: continue
    subprocess.run([sys.executable, 'gen/deghybrid2.py', json.dumps(v), str(ca), str(cb), str(k)],
                   stdout=open(P + f'w2_{w}.log', 'a'), stderr=subprocess.STDOUT, check=True)
