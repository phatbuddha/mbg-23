"""Independent verifier for all integer-program certificates (exact arithmetic only).
 - Farkas leaf: rational u, v >= 0 with  max_{x in box} (A^T(u-v)).x  <  u.lo - v.hi   (box = node bounds)
 - B&B tree: leaf paths must form a complete binary partition of the integer box: at every internal node one
   variable j is split into x_j <= k and x_j >= k+1; a child may be absent only if its box is empty.
Re-implements the check without importing farkas.py."""
import json, sys, argparse, collections, numpy as np, scipy.sparse as sp
from pathlib import Path
ROOT = Path(__file__).resolve().parent
DATA = ROOT / "ilp"
from fractions import Fraction as Fr

def load(p):
    with np.load(p, allow_pickle=False) as z:
        A = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
        lo, hi, lb, ub = (z[k] for k in ("lo", "hi", "lb", "ub"))
        if not np.all(z["integ"] == 1):
            raise ValueError(f"{p}: expected an all-integer model")
    # Stored coefficients/bounds are small integers (or the appropriate infinity).
    # Fail rather than silently truncate a value before Fraction arithmetic.
    for a in (A.data, lo, hi, lb, ub):
        finite = a[np.isfinite(a)]
        if np.any(np.isnan(a)) or np.any(finite != np.trunc(finite)) or np.any(np.abs(finite) >= 2**53):
            raise ValueError(f"{p}: invalid/non-exact integer data")
    if (not np.all(np.isfinite(A.data)) or not np.all(np.isfinite(lb))
            or np.any(np.isposinf(lo)) or np.any(np.isneginf(hi)) or np.any(np.isneginf(ub))):
        raise ValueError(f"{p}: invalid infinity")
    return A, lo, hi, lb, ub

def farkas_ok(A, lo, hi, lb, ub, u, v):
    g, L = {}, Fr(0)
    for sign, mult, bnd in ((1, u, lo), (-1, v, hi)):
        for r, w in mult.items():
            r = int(r); w = Fr(w)
            if not 0 <= r < A.shape[0] or w < 0 or not np.isfinite(bnd[r]): return False
            L += sign * w * int(bnd[r])
            for k in range(A.indptr[r], A.indptr[r + 1]):
                j = int(A.indices[k]); g[j] = g.get(j, Fr(0)) + sign * w * int(A.data[k])
    R = Fr(0)
    for j, gj in g.items():
        if gj > 0:
            if not np.isfinite(ub[j]): return False
            R += gj * int(ub[j])
        elif gj < 0:
            R += gj * int(lb[j])
    return R < L

def tree_ok(A, lo, hi, lb, ub, leaves, depth=0):
    if any(np.isfinite(ub[j]) and ub[j] < lb[j] for j in range(len(lb))):
        return True                                   # empty box: nothing to certify
    if len(leaves) == 1 and len(leaves[0]["path"]) == depth:
        return farkas_ok(A, lo, hi, lb, ub, leaves[0]["u"], leaves[0]["v"])
    if not leaves or any(len(l["path"]) <= depth for l in leaves): return False
    if any(type(l["path"][depth][0]) is not int or
           not 0 <= l["path"][depth][0] < len(lb) or
           l["path"][depth][1] not in ("<=", ">=") or
           type(l["path"][depth][2]) is not int or
           abs(l["path"][depth][2]) >= 2**53 for l in leaves): return False
    splits = {(l["path"][depth][0], l["path"][depth][2] if l["path"][depth][1] == "<=" else l["path"][depth][2] - 1) for l in leaves}
    if len(splits) != 1: return False
    j, k = splits.pop()
    left = [l for l in leaves if l["path"][depth][1] == "<="]
    right = [l for l in leaves if l["path"][depth][1] == ">="]
    ub1 = ub.copy(); ub1[j] = min(ub[j], k)
    lb2 = lb.copy(); lb2[j] = max(lb[j], k + 1)
    okl = tree_ok(A, lo, hi, lb, ub1, left, depth + 1) if left else (ub1[j] < lb[j])
    okr = tree_ok(A, lo, hi, lb2, ub, right, depth + 1) if right else (np.isfinite(ub[j]) and lb2[j] > ub[j])
    return okl and okr

def expected_models():
    vectors = json.loads((ROOT / "c23_degvecs.json").read_text())
    survivors = json.loads((ROOT / "survivors.json").read_text())
    cases = json.loads((ROOT / "case_results.json").read_text())
    # Independently enumerate the possible high-degree multiplicities with S <= 8.
    def enumerate_high(d, remaining, high):
        if d == 12:
            S = sum((k - 3)*c for k, c in high.items())
            n3 = 18 - sum((k - 2)*c for k, c in high.items())
            if n3 >= 0:
                yield {**high, 2: 5 + S, **({3: n3} if n3 else {})}
            return
        for c in range(remaining // (d - 3) + 1):
            yield from enumerate_high(d + 1, remaining - c*(d - 3),
                                      {**high, **({d: c} if c else {})})
    vk = lambda v: tuple(sorted((int(d), c) for d, c in v.items()))
    if collections.Counter(map(vk, vectors)) != collections.Counter(map(vk, enumerate_high(4, 8, {}))):
        raise ValueError("invalid or incomplete degree-vector enumeration")
    if len(set(map(vk, survivors))) != 8 or not set(map(vk, survivors)) <= set(map(vk, vectors)):
        raise ValueError("invalid surviving vectors")
    pairs = ((3, 4), (4, 4), (3, 5), (4, 5), (5, 5))
    if collections.Counter((vk(c["vec"]), tuple(c["case"])) for c in cases) != collections.Counter(
            (vk(v), p) for v in survivors for p in pairs):
        raise ValueError("invalid or incomplete case enumeration")
    if any(c["result"] not in ("FEASIBLE", "INFEASIBLE") for c in cases):
        raise ValueError("unexpected case status")
    # The all-degree-2/3 vector (index zero) is excluded by F3 and also certified.
    expected = {f"ilpx/vec_{i:04d}.npz" for i, v in enumerate(vectors) if v not in survivors}
    expected |= {f"ilpx/case_{i:04d}.npz" for i, c in enumerate(cases) if c["result"] == "INFEASIBLE"}
    if len(vectors) != 67 or len(survivors) != 8 or len(cases) != 40 or len(expected) != 91:
        raise ValueError("unexpected proof case counts")
    return expected


def main():
    parser = argparse.ArgumentParser(description="Check all 91 exact ILP certificates")
    parser.add_argument("--output", type=Path, help="optional fresh JSON verification report")
    args = parser.parse_args()
    res = {}
    expected = expected_models()
    for folder, kind in (("farkas_certs", "farkas"), ("bnb_certs", "bnb")):
        for f in sorted((DATA / folder).glob("*.json")):
            c = json.loads(f.read_text())
            name = c["model"]
            if name not in expected or name in res:
                raise ValueError(f"unexpected or duplicate model: {name}")
            A, lo, hi, lb, ub = load(DATA / name)
            if kind == "farkas":
                verdict = ("farkas", farkas_ok(A, lo, hi, lb, ub, c["u"], c["v"]))
            else:
                verdict = ("bnb(%d leaves)" % len(c["leaves"]),
                           tree_ok(A, lo, hi, lb, ub, c["leaves"]))
            res[name] = verdict
    missing = sorted(expected - res.keys())
    bad = [k for k, v in res.items() if not v[1]]
    print(len(res), "certificates checked;", sum(v[1] for v in res.values()), "valid; invalid:", bad)
    if missing:
        print("Missing:", missing, file=sys.stderr)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(res, indent=2) + "\n")
    return int(bool(missing or bad))


if __name__ == "__main__":
    sys.exit(main())
