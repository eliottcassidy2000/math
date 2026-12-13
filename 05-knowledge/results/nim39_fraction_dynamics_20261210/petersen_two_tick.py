"""Exact binary incidence dynamics on the diameter-two Moore examples."""
from itertools import combinations


def apply(columns, vector):
    output = 0
    while vector:
        bit = vector & -vector
        output ^= columns[bit.bit_length() - 1]
        vector ^= bit
    return output


def rank(columns):
    pivots = {}
    for v in columns:
        while v:
            pivot = v.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = v
                break
            v ^= pivots[pivot]
    return len(pivots)


def power_two(columns):
    return [apply(columns, v) for v in columns]


def moore_check(name, edges, degree):
    line = [sum(1 << i for i, f in enumerate(edges) if len(e & f) == 1) for e in edges]
    twice = power_two(line)
    triple = [apply(line, v) for v in twice]
    assert triple == [v ^ (w if degree % 2 == 0 else 0) for v, w in zip(twice, line)]
    signatures = len(set(twice))
    print(name, "edges and distinct two-tick columns:", len(line), signatures)
    return line, twice


def petersen():
    duads = list(map(frozenset, combinations(range(5), 2)))
    edges = [frozenset((a, b)) for a, b in combinations(duads, 2) if not a & b]
    missing = [next(iter(set(range(5)) - set.union(set(), *e))) for e in edges]
    line, twice = moore_check("Petersen", edges, 3)
    for mask in range(32):
        if mask.bit_count() % 2:
            continue
        cut = {duad for duad in duads if sum((mask >> i) & 1 for i in duad) % 2}
        lifted = sum(1 << j for j, edge in enumerate(edges) if len(edge & cut) % 2)
        expected = sum(1 << j for j, m in enumerate(missing) if (mask >> m) & 1)
        assert lifted == expected and apply(twice, lifted) == lifted
    vertical = [sum(1 << j for j, v in enumerate(missing) if u == v and i != j)
                for i, u in enumerate(missing)]
    assert twice == [sum(1 << j for j, v in enumerate(missing) if u != v) for u in missing]
    assert rank(line) == 8 and rank(twice) == 4
    augmented = [u ^ v for u, v in zip(line, vertical)]
    all_states = (1 << 15) - 1
    assert power_two(augmented) == [all_states ^ (1 << i) for i in range(15)]
    assert rank(augmented) == 14
    print("Petersen ranks at t=1,2:", rank(line), rank(twice), "augmented:", rank(augmented))


def hoffman_singleton():
    # Five pentagons, five pentagrams and their 125 joining edges.
    edges = set()
    for i in range(5):
        for j in range(5):
            a, b = (0, i, j), (1, i, j)
            edges.add(frozenset((a, (0, i, (j+1) % 5))))
            edges.add(frozenset((b, (1, i, (j+2) % 5))))
            for k in range(5):
                edges.add(frozenset((a, (1, k, (i*k+j) % 5))))
    assert len(edges) == 175
    _, twice = moore_check("Hoffman–Singleton", list(edges), 7)
    assert len(set(twice)) == 175


if __name__ == "__main__":
    cycle = [frozenset((i, (i+1) % 5)) for i in range(5)]
    line, twice = moore_check("C5", cycle, 2)
    assert power_two(twice) == line
    petersen()
    hoffman_singleton()
