"""Python wrapper around libbcast + an independent pure-Python certificate checker."""
import ctypes, math, os, itertools

_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libbcast.so"))
U32A = ctypes.POINTER(ctypes.c_uint32)
_lib.bc_ok.argtypes = [ctypes.c_int, U32A, ctypes.c_int, ctypes.c_int]
_lib.bc_fails.argtypes = [ctypes.c_int, U32A, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint32)]
_lib.bc_maxinf.argtypes = [ctypes.c_int, U32A, ctypes.c_int, ctypes.c_int]
_lib.bc_schedule.argtypes = [ctypes.c_int, U32A, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int8)]


def rounds(n):
    return math.ceil(math.log2(n))


def adj_of(n, edges):
    a = (ctypes.c_uint32 * 32)()
    for u, v in edges:
        a[u] |= 1 << v
        a[v] |= 1 << u
    return a


def fails(n, edges, limit=99, T=None):
    T = T or rounds(n)
    m = ctypes.c_uint32(0)
    f = _lib.bc_fails(n, adj_of(n, edges), T, limit, ctypes.byref(m))
    return f, [i for i in range(n) if m.value >> i & 1]


def is_broadcast(n, edges, T=None):
    return fails(n, edges, 1, T)[0] == 0


def maxinf(n, edges, s, T=None):
    return _lib.bc_maxinf(n, adj_of(n, edges), s, T or rounds(n))


def schedule(n, edges, s, T=None):
    """Returns list of rounds, each a list of (caller, callee) calls, or None."""
    T = T or rounds(n)
    buf = (ctypes.c_int8 * (T * 32))()
    if not _lib.bc_schedule(n, adj_of(n, edges), s, T, buf):
        return None
    out = []
    for t in range(T):
        out.append([(u, buf[t * 32 + u]) for u in range(32) if buf[t * 32 + u] >= 0])
    return out


def check_certificate(n, edges, scheds, T=None):
    """Independent check: scheds[s] is a list of rounds of calls for source s."""
    T = T or rounds(n)
    E = {frozenset(e) for e in edges}
    assert all(len(e) == 2 for e in E)
    for s in range(n):
        sc = scheds[s]
        assert len(sc) <= T
        inf = {s}
        for calls in sc:
            busy = set()
            new = set()
            for u, v in calls:
                assert frozenset((u, v)) in E, ("non-edge", s, u, v)
                assert u in inf and v not in inf, ("bad direction", s, u, v)
                assert u not in busy and v not in busy and v not in new, ("double call", s, u, v)
                busy.add(u); new.add(v)
            inf |= new
        assert inf == set(range(n)), ("incomplete", s, len(inf))
    return True


def knodel(n):
    h = n // 2
    d = int(math.floor(math.log2(n)))
    E = set()
    for j in range(h):
        for k in range(d):
            E.add((j, h + (j + 2 ** k - 1) % h))
    return sorted(E)


def hypercube(k):
    return [(u, u ^ (1 << b)) for u in range(2 ** k) for b in range(k) if u < u ^ (1 << b)]
