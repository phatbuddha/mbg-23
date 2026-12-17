"""Recheck the published evidence in a fresh output directory.

Default: the two explicit witnesses and all 91 ILP certificates.
The optional p25 and graph stages regenerate and independently check LRAT proofs.
"""
import argparse
import collections
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CERTS = ROOT / "certs"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_text())


def read_jobs(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def key(job):
    return (tuple(sorted((int(d), c) for d, c in job["vec"].items())),
            job["ca"], job["cb"], job["shape"])


def check_cube_file(path, base, count):
    jobs = read_jobs(path)
    require(len(jobs) == count + 1, f"{path.name}: wrong cube count")
    cubes, coverage = jobs[:-1], jobs[-1]
    require(all(key(j) == base for j in jobs), f"{path.name}: inconsistent base case")
    require("units" not in coverage and coverage.get("encoded") == [],
            f"{path.name}: coverage must use the unrestricted base")
    require(all("clauses_neg_cubes" not in j and "units" in j for j in cubes),
            f"{path.name}: malformed cube")
    expected = collections.Counter(
        frozenset((v, not val) for v, val in j["units"]) for j in cubes)
    actual = collections.Counter(
        frozenset((v, val) for v, val in cl) for cl in coverage["clauses_neg_cubes"])
    require(expected == actual, f"{path.name}: coverage clauses are not the negated cubes")
    require(all(len(c) == len(set(v for v, _ in c)) and all(type(v) is int and
            0 <= v < 23 and type(b) is bool for v, b in c) for c in expected),
            f"{path.name}: invalid degree-2 assignment")
    require(len(expected) == count, f"{path.name}: repeated cubes")
    return jobs


def published_graph_jobs():
    """Check that the archived job families coincide with the enumerated surviving cases."""
    from enc3 import shapes
    from enc2 import par

    tree_shapes = shapes(23, 5)
    require(len(tree_shapes) == 66, "wrong shape count")
    cases = read_json(ROOT / "case_results.json")
    survivors = read_json(ROOT / "survivors.json")
    pairs = [(3, 4), (4, 4), (3, 5), (4, 5), (5, 5)]
    def vk(v):
        return tuple(sorted((int(d), c) for d, c in v.items()))
    require(collections.Counter((vk(r["vec"]), tuple(r["case"])) for r in cases) ==
            collections.Counter((vk(v), p) for v in survivors for p in pairs),
            "case enumeration is incomplete")
    require(all(r["result"] in ("FEASIBLE", "INFEASIBLE") for r in cases),
            "unexpected case result")
    expected = set()
    for r in cases:
        if r["result"] != "FEASIBLE":
            continue
        v, (a, b) = r["vec"], r["case"]
        counts = collections.Counter()
        for d, c in v.items():
            counts[min(int(d), 5)] += c
        orientations = [(b, a)] if a == 3 else [(a, b)] if a == b else [(a, b), (b, a)]
        for ca, cb in orientations:
            if not counts[ca] or not counts[cb] or (ca == cb and counts[ca] < 2):
                continue
            for k, shape in enumerate(tree_shapes):
                td = lambda x: 1 + sum(y != 0 and par(y) == x for y in shape)
                if (ca < 5 and td(1) > ca) or (cb < 5 and td(2) > cb):
                    continue
                expected.add(key(dict(vec=v, ca=ca, cb=cb, shape=k)))
    direct = read_jobs(CERTS / "jobs16.txt")
    require(len(direct) == 16, "wrong direct-job count")
    last = read_jobs(CERTS / "cubejobs.txt")
    bases = [key(j) for j in direct] + [key(last[0])]
    require(len(set(bases)) == 17 and set(bases) == expected, "missing or extra graph family")
    jobs = [(f"job{i}", j) for i, j in enumerate(direct[:14])]
    for filename, base, count in (("job14_cubejobs.txt", bases[14], 64),
                                  ("job15_cubejobs.txt", bases[15], 64),
                                  ("cubejobs.txt", bases[16], 448)):
        jobs.extend((j["tag"], j) for j in check_cube_file(CERTS / filename, base, count))
    require(len(jobs) == 593 and len({tag for tag, _ in jobs}) == 593,
            "wrong total graph certificate count")
    return jobs


def published_p25_jobs():
    models = sorted((ROOT / "ilp/p25x").glob("*.npz"))
    expected = {f"p25_{p}_s{i:02d}_0000" for p in ("43", "44", "53") for i in range(66)}
    require({p.stem for p in models} == expected, "missing or extra P2.5 model")
    jobs = [(m.stem, m, m.with_suffix(".extra.json")) for m in models]
    require(all(extra.is_file() for _, _, extra in jobs), "missing P2.5 cap row")
    return jobs


def run(cmd, env=None, log=None):
    if log is None:
        subprocess.run(cmd, check=True, cwd=ROOT, env=env)
        return
    with log.open("w") as f:
        proc = subprocess.run(cmd, cwd=ROOT, env=env, stdout=f, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(log.read_text()[-4000:], file=sys.stderr)
        raise RuntimeError(f"command failed ({proc.returncode}): see {log}")
    lines = log.read_text().splitlines()
    require("s VERIFIED UNSAT" in lines, f"checker did not certify UNSAT: {log}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("quick", "p25", "graph", "all"), default="quick")
    parser.add_argument("--output-dir", type=Path, default=Path("build/verification"))
    parser.add_argument("--keep-proofs", action="store_true",
                        help="keep every generated CNF/DRAT/LRAT after successful checking")
    parser.add_argument("--jobs-file", type=Path,
                        help="recheck only this graph job list (not a complete lower-bound run)")
    parser.add_argument("--limit", type=int, help="check only the first N jobs (smoke test)")
    args = parser.parse_args()
    require(args.jobs_file is None or args.stage == "graph", "--jobs-file requires --stage graph")
    require(args.limit is None or args.limit > 0 and args.stage in ("p25", "graph"),
            "--limit requires graph/p25 and a positive count")
    env = dict(os.environ, PYTHON=sys.executable)
    env.pop("CNF_ONLY", None)
    if args.stage in ("quick", "all"):
        run([sys.executable, str(ROOT / "verify_broadcast.py"), str(ROOT / "cert_23_33.json"),
             "--expect-n", "23", "--expect-edges", "33"])
        run([sys.executable, str(ROOT / "verify_broadcast.py"), str(ROOT / "B18_22_certificate.json"),
             "--expect-n", "18", "--expect-edges", "22"])
        run([sys.executable, str(ROOT / "verify_ilp_certs.py")])
    if args.stage == "quick":
        return
    for tool in (env.get("DRAT_TRIM", "drat-trim"), env.get("CAKE_LPR", "cake_lpr")):
        require(shutil.which(tool), f"missing proof checker: {tool} (see README)")
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    if args.stage in ("graph", "all"):
        run(["gcc", "-O3", "-shared", "-fPIC", "-o", str(ROOT / "libbcast.so"), str(ROOT / "bcast.c")])
    batches = []
    if args.stage in ("p25", "all"):
        batch = [(tag, ["bash", str(ROOT / "ilpcert.sh"), str(m), str(out / tag), str(extra)],
                  dict(env, INTALL="1")) for tag, m, extra in published_p25_jobs()]
        batches.append(("P2.5", batch))
    if args.stage in ("graph", "all"):
        jobs = ([(j.get("tag", f"job{i}"), j) for i, j in enumerate(read_jobs(args.jobs_file))]
                if args.jobs_file else published_graph_jobs())
        batch = [(tag, ["bash", str(ROOT / "certjob.sh"), json.dumps(j), str(out / tag)],
                  dict(env, NN="23", MM="32")) for tag, j in jobs]
        batches.append(("Graph", batch))
    for stage, batch in batches:
        require(all(Path(tag).name == tag and tag not in ("", ".", "..") for tag, _, _ in batch),
                "invalid job tag")
        require(len({tag for tag, _, _ in batch}) == len(batch), "duplicate job tag")
        todo = batch[:args.limit]
        print(f"{stage}: checking {len(todo)}/{len(batch)} jobs", flush=True)
        for i, (tag, cmd, jobenv) in enumerate(todo, 1):
            print(f"[{i}/{len(todo)}] {tag}", flush=True)
            run(cmd, jobenv, out / f"{tag}.recheck.log")
            if not args.keep_proofs:
                for suffix in (".cnf", ".drat", ".lrat", ".cnf.map.json", ".cnf.model.npz"):
                    (out / (tag + suffix)).unlink(missing_ok=True)
        print(f"{stage}: {len(todo)} independently checked UNSAT", flush=True)
    print(f"Finished requested {'subset' if args.limit or args.jobs_file else 'stage(s)'}. Logs: {out}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, subprocess.CalledProcessError, OSError) as exc:
        sys.exit(f"FAILED: {exc}")
