"""SAT encoding: does a broadcast graph on n vertices with exactly m edges exist?

Variables
  e[i,j]        edge between i<j
  a[s,v,t]      (v != s) v becomes informed exactly at round t (1..T) when s broadcasts
  c[s,u,v,t]    u calls v in round t (v != s, u != v)

Constraints per source s
  exactly one a[s,v,t] over t, for each v != s              (everyone informed within T)
  c[s,u,v,t] -> e[u,v]
  c[s,u,v,t] -> a[s,v,t]
  c[s,u,v,t] -> u informed by round t-1  (u == s, or OR_{t'<t} a[s,u,t'])
  a[s,v,t]   -> OR_u c[s,u,v,t]
  at most one call made by u in round t
  (optional, redundant) #informed by end of round t <= 2^t

Global
  sum e = m   (m edges; enough since adding edges preserves the broadcast property)
  min degree >= dmin where dmin is the least d with 1 + sum_{i=1..d} 2^(T-i) >= n  (implied)
  symmetry breaking sb_l (Codish et al.): for all i<j, row_i minus {i,j} <=lex row_j minus {i,j}
"""
import itertools, math
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType


def dmin(n, T):
    d, tot = 0, 1
    while tot < n:
        d += 1
        tot += 2 ** (T - d)
    return d


def encode(n, m, T=None, symbreak=True, redundant=True, eq=True):
    T = T or math.ceil(math.log2(n))
    pool = IDPool()
    cnf = CNF()
    E = lambda i, j: pool.id(("e", min(i, j), max(i, j)))
    A = lambda s, v, t: pool.id(("a", s, v, t))
    C = lambda s, u, v, t: pool.id(("c", s, u, v, t))
    V = range(n)
    for i, j in itertools.combinations(V, 2):
        E(i, j)
    edge_lits = [E(i, j) for i, j in itertools.combinations(V, 2)]

    def card(lits, k, kind):
        f = {"le": CardEnc.atmost, "ge": CardEnc.atleast, "eq": CardEnc.equals}[kind]
        enc = f(lits=lits, bound=k, vpool=pool, encoding=EncType.seqcounter if len(lits) < 40 else EncType.totalizer)
        cnf.extend(enc.clauses)

    card(edge_lits, m, "eq" if eq else "le")
    dm = dmin(n, T)
    for v in V:
        card([E(v, u) for u in V if u != v], dm, "ge")

    for s in V:
        for v in V:
            if v == s:
                continue
            card([A(s, v, t) for t in range(1, T + 1)], 1, "eq")
        for t in range(1, T + 1):
            for v in V:
                if v == s:
                    continue
                callers = []
                for u in V:
                    if u == v:
                        continue
                    if u != s and t == 1:
                        continue  # only the source can call in round 1
                    c = C(s, u, v, t)
                    callers.append(c)
                    cnf.append([-c, E(u, v)])
                    cnf.append([-c, A(s, v, t)])
                    if u != s:
                        cnf.append([-c] + [A(s, u, tp) for tp in range(1, t)])
                cnf.append([-A(s, v, t)] + callers)
            for u in V:
                outs = [C(s, u, v, t) for v in V if v != u and v != s and (u == s or t > 1)]
                if len(outs) > 1:
                    card(outs, 1, "le")
        if redundant:
            for t in range(1, T):
                # informed (excluding s) by round t is at most 2^t - 1
                lits = [A(s, v, tp) for v in V if v != s for tp in range(1, t + 1)]
                card(lits, 2 ** t - 1, "le")
    if symbreak:
        for i, j in itertools.combinations(V, 2):
            cols = [k for k in V if k != i and k != j]
            x = [E(i, k) for k in cols]
            y = [E(j, k) for k in cols]
            lex_le(cnf, pool, x, y, (i, j))
    return cnf, pool, E


def lex_le(cnf, pool, x, y, tag):
    """x <=lex y (first position most significant)."""
    prev = None  # None means 'prefix equal' is true
    for k in range(len(x)):
        g = [] if prev is None else [-prev]
        cnf.append(g + [-x[k], y[k]])  # equal so far -> x_k <= y_k
        if k == len(x) - 1:
            break
        eqk = pool.id(("lexeq", tag, k))
        cnf.append(g + [x[k], y[k], eqk])
        cnf.append(g + [-x[k], -y[k], eqk])
        prev = eqk


def decode_edges(model, n, E):
    pos = {l for l in model if l > 0}
    return [(i, j) for i, j in itertools.combinations(range(n), 2) if E(i, j) in pos]
