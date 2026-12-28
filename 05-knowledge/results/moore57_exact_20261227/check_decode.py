"""Small Moore graph recovery and two hostile partial controls."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

from decode import recover


def hs():
    g = [set() for _ in range(50)]
    def add(x, y):
        g[x].add(y)
        g[y].add(x)
    for i in range(5):
        for a in range(5):
            add(5*i+a, 5*i+(a+1) % 5)
            add(25+5*i+a, 25+5*i+(a+2) % 5)
            for j in range(5):
                add(5*i+a, 25+5*j+(a+i*j) % 5)
    return g


def table(g, root):
    branches = [sorted(g[x]-{root}) for x in sorted(g[root])]
    return {(i, j): [b.index(next(iter(g[x].intersection(b)))) for x in a]
            for i, a in enumerate(branches) for j, b in enumerate(branches) if i < j}


def controls():
    assert recover(2, {}).status == "complete"
    p = {(0, 1): [0, 1], (0, 2): [0, 1]}
    assert recover(3, p).tables == p | {(1, 2): [1, 0]}
    assert recover(3, p | {(1, 2): [0, 1]}).status == "impossible"
    print("Degree 2 and 3 positives and triangle rejection passed")
    g = hs()
    print("Hoffman-Singleton, 50 roots, every subset of k marked branches")
    for k in range(1, 8):
        stats, costs = Counter(), set()
        for root in range(50):
            full = table(g, root)
            for marked in combinations(range(7), k):
                partial = {(i, j): v for (i, j), v in full.items()
                           if i in marked or j in marked}
                out = recover(7, partial)
                assert out.status in ("complete", "stalled")
                if out.status == "complete":
                    assert out.tables == full
                stats[out.status] += 1
                costs.add((out.excess, out.rounds, out.by_singleton, out.by_capacity))
        print(k, sorted(stats.items()), "excess, rounds, single, capacity", sorted(costs))
    # One full star plus six edges forces the rest, including a capacity step.
    full = table(g, 0)
    extra = [(11, 33), (16, 27), (21, 27), (12, 35), (11, 40), (23, 30)]
    out = recover(7, {k: v for k, v in full.items() if k[0] == 0}, extra)
    assert out.tables == full and out.by_capacity >= 1
    print("One star with six edges, rounds, single, capacity", out.rounds,
          out.by_singleton, out.by_capacity)


def hostile():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"moore57_six_20261227"))
    import check_six
    import check_symmetric
    for tag, charts in [("A56", check_six.chart(check_six.example())),
                        ("S56", check_symmetric.build())]:
        inp = {(i, j): [z-8 for z in perm] for (i, j), perm in charts.items() if i < j}
        assert len(inp) == 218
        out = recover(57, inp)
        print(tag, "four stars", out.status, "excess", out.excess)
        assert out.status == "stalled" and out.rounds == 0


if __name__ == "__main__":
    controls()
    hostile()
