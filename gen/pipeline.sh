#!/bin/bash
# usage: NN=13 MM=17 P=v13_17_ gen/pipeline.sh
set -e
cd "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
DMAX=$((2 + 2*MM - 2*NN))
python3 gen/degvecs.py $NN $MM
TL=300 python3 gen/typeilp_batch.py $NN $MM $DMAX > ${P}batch.log
python3 - <<PY
import json
r=json.load(open("${P}degvec_results.json")); assert all(x['result'] in ('FEASIBLE','INFEASIBLE') for x in r)
s=[x['vec'] for x in r if x['result']=='FEASIBLE']; json.dump(s, open("${P}survivors.json","w"))
print(len(r),"vectors,",len(s),"survive the type program:", s)
PY
TL=300 python3 gen/typeilp_cases.py $NN $MM $DMAX > ${P}cases.log
python3 gen/jobs2.py
python3 - <<PY
import json
cr=json.load(open("${P}case_results.json")); assert all(r['result'] in ('FEASIBLE','INFEASIBLE') for r in cr)
jobs=json.load(open("${P}jobs2.json"))
OR={(3,4):[(4,3)],(4,4):[(4,4)],(3,5):[(5,3)],(4,5):[(4,5),(5,4)],(5,5):[(5,5)]}
todo=[]
for r in cr:
    if r['result']!='FEASIBLE': continue
    v={str(k):c for k,c in r['vec'].items()}
    for ca,cb in OR[tuple(r['case'])]: todo += [j for j in jobs if j[0]==v and (j[1],j[2])==(ca,cb)]
json.dump(todo, open("${P}todo2.json","w"))
print("surviving (vector, case):", [(r['vec'], r['case']) for r in cr if r['result']=='FEASIBLE'], "->", len(todo), "SAT jobs")
PY
python3 gen/run2.py 0 1
python3 - <<PY
import json, collections
rs=[json.loads(l) for l in open("${P}deghybrid2.jsonl")] if __import__('os').path.exists("${P}deghybrid2.jsonl") else []
print("graph-level jobs:", len(rs), collections.Counter(r['result'] for r in rs))
for r in rs:
    if r['result']=='SAT': print("FOUND graph:", r['vec'], r['ca'], r['cb'], r['shape'], len(r['edges']), "edges")
PY
