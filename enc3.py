"""Case-split encoding.  Precondition (checked by caller): every vertex has degree >= 2 and 2m < 3n,
so some vertex has degree exactly 2.  Name it vertex 0 and fix one optimal broadcast scheme from it:
its occupied binomial-tree labels form a down-closed 'shape' of size n whose root has exactly 2 children.
Vertices are numbered by their label in that scheme, so the scheme's 21+1 tree edges are fixed and vertex 0
has no other edges.  All other sources keep the full binomial-labelling encoding (enc2)."""
import itertools, math
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from enc import dmin
from enc2 import hb, par


def shapes(n, T, rootdeg=2):
    """All down-closed label sets of size n in the binomial tree on 2^T labels whose root has exactly
    `rootdeg` occupied children; deduplicated up to rooted-tree isomorphism."""
    S = 1 << T
    children = {x: [x + (1 << j) for j in range(hb(x) + 1 if x else 0, T)] for x in range(S)}
    out = {}

    def canon(occ):
        def c(x):
            return "(" + "".join(sorted(c(y) for y in children[x] if y in occ)) + ")"
        return c(0)

    for rc in itertools.combinations(children[0], rootdeg):
        # grow down-closed sets: enumerate subsets of the subtrees of chosen root children
        base = {0}
        frontier_sets = [frozenset(base)]

        def rec(occ, cand):
            if len(occ) == n:
                k = canon(occ)
                out.setdefault(k, sorted(occ))
                return
            if not cand:
                return
            x, rest = cand[0], cand[1:]
            # skip x entirely (and hence its subtree)
            rec(occ, [y for y in rest if not is_desc(y, x)])
            # take x
            rec(occ | {x}, sorted(rest + [y for y in children[x]]))

        def is_desc(y, x):
            while y and y != x:
                y = par(y)
            return y == x

        rec(frozenset({0}), sorted(rc))
    return list(out.values())


def encode(n, m, shape, T=None):
    T = T or math.ceil(math.log2(n))
    S = 1 << T
    pool = IDPool(); cnf = CNF()
    E = lambda i, j: pool.id(("e", min(i, j), max(i, j)))
    L = lambda s, v, x: pool.id(("L", s, v, x))
    V = range(n)
    for i, j in itertools.combinations(V, 2): E(i, j)
    idx = {x: i for i, x in enumerate(shape)}  # label -> vertex
    tree = set()
    for x in shape:
        if x:
            tree.add((min(idx[x], idx[par(x)]), max(idx[x], idx[par(x)])))
    for e in tree: cnf.append([E(*e)])
    for j in V:
        if j and (0, j) not in tree: cnf.append([-E(0, j)])

    def card(lits, k, kind):
        f = {"le": CardEnc.atmost, "ge": CardEnc.atleast, "eq": CardEnc.equals}[kind]
        cnf.extend(f(lits=lits, bound=k, vpool=pool, encoding=EncType.seqcounter if len(lits) < 40 else EncType.totalizer).clauses)

    card([E(i, j) for i, j in itertools.combinations(V, 2)], m, "eq")
    dm = dmin(n, T)
    for v in V: card([E(v, u) for u in V if u != v], dm, "ge")
    for s in V:
        if s == 0:
            continue
        others = [v for v in V if v != s]
        O = lambda x: pool.id(("O", s, x))
        for v in others: card([L(s, v, x) for x in range(1, S)], 1, "eq")
        for x in range(1, S): card([L(s, v, x) for v in others], 1, "le")
        for x in range(1, S):
            y = par(x)
            cnf.append([-O(x)] + [L(s, v, x) for v in others])
            for v in others: cnf.append([-L(s, v, x), O(x)])
            if y: cnf.append([-O(x), O(y)])
            for v in others:
                if y == 0:
                    cnf.append([-L(s, v, x), E(s, v)])
                else:
                    for u in others:
                        if u != v: cnf.append([-L(s, v, x), -L(s, u, y), E(u, v)])
        card([O(x) for x in range(1, S)], n - 1, "eq")
    return cnf, pool, E, tree
