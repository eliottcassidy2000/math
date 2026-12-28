"""Exact 224-vertex cubic example at the Fano hexagon bound."""

from collections import Counter
from itertools import combinations


def make_example():
    adj = {}
    color = {}
    label = {}

    def vertex(c, a):
        v = len(adj)
        color[v] = c
        label[v] = a
        adj[v] = set()
        return v

    def connect(v, w):
        assert v != w and w not in adj[v]
        adj[v].add(w)
        adj[w].add(v)

    # Zero sheets. The star matchings are identities.
    for size in (4, 4, 6):
        V = [[vertex(c, 0) for _ in range(size)] for c in range(4)]
        for s in range(size):
            for c in (1, 2, 3):
                connect(V[0][s], V[c][s])
            connect(V[1][s], V[2][(s + 1) % size])
            connect(V[2][s], V[3][(s + 1) % size])
            jump = 3 if size == 6 and s % 2 == 0 else 1
            connect(V[3][s], V[1][(s + jump) % size])

    # Pure nonzero sheets. The three shifts are 0,1,2 mod 3.
    for _ in range(7):
        V = {(t, c, a): vertex(c, 2**a)
             for t in range(2) for c in range(4) for a in range(3)}
        for c in range(4):
            for a in range(3):
                for d in (1, 2, 3):
                    connect(V[0, c, a], V[1, c ^ d, (a + d - 1) % 3])
    return adj, color, label


def main():
    adj, color, label = make_example()
    assert len(adj) == 224
    assert Counter((color[v], label[v]) for v in adj) == {
        (c, a): 14 for c in range(4) for a in (0, 1, 2, 4)}
    for v, nb in adj.items():
        assert len(nb) == 3 and {color[w] for w in nb} == set(range(4)) - {color[v]}
        assert sorted(label[w] for w in nb) == ([1, 2, 4] if label[v] else [0, 0, 0])
    local = Counter()
    counts = Counter()

    def walk(path):
        v = path[-1]
        for w in adj[v]:
            if w == path[0] and len(path) >= 3:
                assert len(path) == 6
                if path[1] < path[-1]:
                    counts[bool(label[w]), len({color[x] for x in path})] += 1
                    local.update(path)
            if len(path) < 6 and w > path[0] and w not in path:
                walk(path + [w])

    for v in adj:
        walk([v])
    assert sum(counts.values()) == 156
    print("Cubic cover: 224 vertices, 14 per class/label, girth 6")
    for flag in (False, True):
        distribution = Counter(local[v] for v in adj if bool(label[v]) == flag)
        print("nonzero" if flag else "zero", "3/4-class hexagons:",
              counts[flag, 3], counts[flag, 4], "local counts:", sorted(distribution.items()))
    print("Total hexagons:", sum(counts.values()))


if __name__ == "__main__":
    main()
