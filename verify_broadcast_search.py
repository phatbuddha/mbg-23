# Fully independent re-check: no shared code. Exhaustive search over informed sets,
# trying every matching (not only maximal ones) via partial injective assignments.
import json, sys, functools
d = json.load(open(sys.argv[1])); n = d["n"]; E = [tuple(e) for e in d["edges"]]
nbr = {v: set() for v in range(n)}
for u, v in E:
    nbr[u].add(v); nbr[v].add(u)
T = (n - 1).bit_length()
nbr = {v: frozenset(ns) for v, ns in nbr.items()}

def can_finish(I, t):
    @functools.lru_cache(None)
    def go(I, t):
        if len(I) == n: return True
        if t == T or len(I) * 2 ** (T - t) < n: return False
        callers = sorted(I)
        # enumerate all partial injective assignments caller->uninformed neighbour, keep maximal results by set
        results = {frozenset()}
        for u in callers:
            nxt = set()
            for S in results:
                nxt.add(S)
                for w in nbr[u] - I - S:
                    nxt.add(S | {w})
            # dedupe by reached set; keep only maximal ones to bound size
            results = nxt
        # monotonicity: only maximal reached sets matter
        res = sorted(results, key=len, reverse=True)
        maxl = []
        for S in res:
            if not any(S <= M for M in maxl): maxl.append(S)
        return any(go(I | S, t + 1) for S in maxl)
    return go(I, t)

bad = [s for s in range(n) if not can_finish(frozenset([s]), 0)]
print("n", n, "edges", len({tuple(sorted(e)) for e in E}), "T", T, "failing sources:", bad)

sys.exit(bool(bad))
