"""Check an explicit graph and all its broadcast schedules using only Python."""
import argparse
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(data):
    n = data["n"]
    require(type(n) is int and n >= 1, "invalid vertex count")
    vertices = set(range(n))
    edges = set()
    for edge in data["edges"]:
        require(isinstance(edge, list) and len(edge) == 2, "invalid edge")
        u, v = edge
        require(type(u) is int and type(v) is int and u in vertices and v in vertices
                and u != v, "invalid edge endpoints")
        key = tuple(sorted((u, v)))
        require(key not in edges, "duplicate edge")
        edges.add(key)
    T = (n - 1).bit_length()
    schedules = data["schedules"]
    require(set(schedules) == {str(s) for s in vertices}, "wrong source set")
    for s in range(n):
        rounds = schedules[str(s)]
        require(len(rounds) <= T, f"source {s}: too many rounds")
        informed = {s}
        for t, calls in enumerate(rounds, 1):
            busy, new = set(), set()
            for u, v in calls:
                require(type(u) is int and type(v) is int
                        and tuple(sorted((u, v))) in edges,
                        f"source {s}, round {t}: non-edge")
                require(u in informed and v not in informed,
                        f"source {s}, round {t}: invalid call direction")
                require(u not in busy and v not in busy,
                        f"source {s}, round {t}: repeated participant")
                busy.update((u, v))
                new.add(v)
            informed.update(new)
        require(informed == vertices, f"source {s}: incomplete broadcast")
    return n, len(edges), T


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--expect-n", type=int)
    parser.add_argument("--expect-edges", type=int)
    args = parser.parse_args()
    try:
        n, m, T = verify(json.loads(args.certificate.read_text()))
        require(args.expect_n is None or n == args.expect_n, "unexpected vertex count")
        require(args.expect_edges is None or m == args.expect_edges, "unexpected edge count")
    except (OSError, ValueError, TypeError, KeyError) as e:
        parser.exit(1, f"INVALID: {e}\n")
    print(f"VERIFIED: n={n}, edges={m}, T={T}, all {n} sources")


if __name__ == "__main__":
    main()
