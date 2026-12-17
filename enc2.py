"""Binomial-tree-labelling SAT encoding of 'broadcast graph on n vertices with m edges'.
A T-round broadcast scheme from s  <=>  an injective labelling of V into {0..2^T-1}, s -> 0,
such that every occupied label x>0 has its parent label p(x) = x - 2^hb(x) occupied by a neighbour.
(Occupant of p(x) calls occupant of x in round hb(x)+1; siblings have distinct hb, so one call per round.)"""
import itertools, math
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from enc import dmin, lex_le

def hb(x): return x.bit_length() - 1
def par(x): return x - (1 << hb(x))

def encode(n, m, T=None, symbreak=True, eq=True, extra=True):
    T = T or math.ceil(math.log2(n))
    S = 1 << T
    pool = IDPool(); cnf = CNF()
    E = lambda i, j: pool.id(("e", min(i, j), max(i, j)))
    L = lambda s, v, x: pool.id(("L", s, v, x))
    V = range(n)
    for i, j in itertools.combinations(V, 2): E(i, j)
    def card(lits, k, kind):
        f = {"le": CardEnc.atmost, "ge": CardEnc.atleast, "eq": CardEnc.equals}[kind]
        cnf.extend(f(lits=lits, bound=k, vpool=pool, encoding=EncType.seqcounter if len(lits) < 40 else EncType.totalizer).clauses)
    card([E(i, j) for i, j in itertools.combinations(V, 2)], m, "eq" if eq else "le")
    dm = dmin(n, T)
    for v in V: card([E(v, u) for u in V if u != v], dm, "ge")
    for s in V:
        others = [v for v in V if v != s]
        for v in others: card([L(s, v, x) for x in range(1, S)], 1, "eq")
        for x in range(1, S): card([L(s, v, x) for v in others], 1, "le")
        for x in range(1, S):
            y = par(x)
            for v in others:
                if y == 0:
                    cnf.append([-L(s, v, x), E(s, v)])
                else:
                    cnf.append([-L(s, v, x)] + [L(s, u, y) for u in others if u != v])
                    for u in others:
                        if u != v: cnf.append([-L(s, v, x), -L(s, u, y), E(u, v)])
        if extra:
            # occupancy vars and downward closure; exactly n-1 occupied labels
            O = lambda x: pool.id(("O", s, x))
            for x in range(1, S):
                cnf.append([-O(x)] + [L(s, v, x) for v in others])
                for v in others: cnf.append([-L(s, v, x), O(x)])
                if par(x) != 0: cnf.append([-O(x), O(par(x))])
            card([O(x) for x in range(1, S)], n - 1, "eq")
    if symbreak:
        for i, j in itertools.combinations(V, 2):
            cols = [k for k in V if k not in (i, j)]
            lex_le(cnf, pool, [E(i, k) for k in cols], [E(j, k) for k in cols], (i, j))
    return cnf, pool, E
