"""Sharp hexagon endpoints for cubic four-color covers alone."""
from itertools import combinations

n = 56


def test(switch):
    adj = {v: set() for v in range(4 * n)}

    def edge(x, y):
        adj[x].add(y)
        adj[y].add(x)

    for x in range(n):
        for i in range(1, 4):
            edge(x, n * i + x)
        for i, j in [(1, 2), (2, 3), (3, 1)]:
            y = 4-x if switch and i == 3 and x in (0, 4) else x
            edge(n*i+x, n*j+4*(y//4)+(y+1) % 4)
    for v, row in adj.items():
        assert len(row) == 3
        assert {w // n for w in row} == set(range(4)) - {v // n}

    def count(path):
        total = 0
        for v in adj[path[-1]]:
            if v == path[0] and len(path) >= 3:
                assert len(path) == 6
                total += 1
            elif len(path) < 6 and v not in path:
                total += count(path + (v,))
        return total

    directed = sum(count((v,)) for v in adj)
    assert directed % 12 == 0

    def transport(face, start):
        i = face.index(start)
        cols = face[i+1:] + face[:i+1]
        out = []
        for x in range(n):
            v = n * start + x
            for col in cols:
                v, = (w for w in adj[v] if w // n == col)
            out.append(v % n)
        return out

    faces = [(0, 1, 2), (0, 2, 3), (0, 3, 1), (1, 3, 2)]
    trans = []
    for t in faces:
        p = transport(t, t[0])
        trans.append(sum(p[p[i]] == i for i in range(n)) // 2)
    dist = []
    for a, b in combinations(faces, 2):
        q = []
        for i in sorted(set(a) & set(b)):
            p, r = transport(a, i), transport(b, i)
            q.append(sum(x != y for x, y in zip(p, r)))
        assert q[0] == q[1]
        dist.append(q[0])
    h = directed // 12
    assert h == 336 - sum(dist) + sum(trans)
    print("switched", switch, "distances", dist, "transpositions", trans, "hexagons", h)
    return h


assert test(False) == 336
assert test(True) == 324
