"""Enumerate admissible patterns of diameter <=182 and test the five-bit code."""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd


def viable(width, target):
    """Half-offsets including 0. The prime list covers targets through 40."""
    assert 2 <= target <= 40
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    families = [
        [sum(1 << i for i in range(j, width + 1, p)) for j in range(1, p)]
        for p in primes if p <= target
    ]
    explored = set()
    found = set()

    def visit(allowed):
        if allowed in explored or allowed.bit_count() < target:
            return
        explored.add(allowed)
        for family in families:
            if all(allowed & mask for mask in family):
                for mask in family:
                    visit(allowed & ~mask)
                return
        rest = [i for i in range(1, width + 1) if allowed >> i & 1]
        for subset in combinations(rest, target - 1):
            found.add((0,) + subset)

    visit((2 << width) - 1)
    print("size", target, "domains visited", len(explored), "patterns", len(found))
    return sorted(found)


def triangle(t):
    row = tuple(b - a for a, b in zip(t, t[1:]))
    while row:
        yield row
        row = tuple(abs(a - b) for a, b in zip(row, row[1:]))


def code(g):
    low = [sum(g[j + u] for u in (0, 4, 16, 20)) % 2 for j in (4, 6, 9, 10)]
    high = sum(g[j] // 2 for j in (1, 3, 31, 35, 37)) % 2
    return tuple(low + [high])


def main():
    words = viable(91, 39)
    assert len(words) == 26 and all(w[-1] == 91 for w in words)
    assert not viable(91, 40)
    for w in words:
        rev = tuple(91 - x for x in reversed(w))
        assert rev in words and rev != w
    data = [list(triangle(w)) for w in words]
    binary = Counter(next(d for d, row in enumerate(t) if max(row) <= 1) for t in data)
    bad = Counter(next((d for d, row in enumerate(t) if gcd(*row) != 1), 38)
                  for t in data)
    assert binary == {4: 12, 7: 2, 9: 8, 14: 2, 16: 2}
    assert bad == {36: 4, 37: 4, 38: 18}
    print("first binary", binary, "first imprimitive (38 = never)", bad)
    by_low = defaultdict(list)
    for i, t in enumerate(data):
        by_low[tuple(x % 2 for x in t[0])].append(i)
        assert code(t[0])[:4] == tuple(t[20][j] for j in (4, 6, 9, 10))
    assert Counter(map(len, by_low.values())) == {1: 18, 2: 4}
    assert len({code(t[0]) for t in data}) == 26
    for ids in by_low.values():
        if len(ids) == 2:
            a, b = (data[i] for i in ids)
            assert next(d for d in range(38) if a[d] == b[d]) == 9
            print("collision", ids, [(i, x, y) for i, (x, y) in
                                     enumerate(zip(a[0], b[0])) if x != y])
    print("five-bit code verified")
    for distance in range(1, 10):
        edges = [(i, j) for i, t in enumerate(words) for j, u in enumerate(words)
                 if tuple(x - t[distance] for x in t[distance:]) == u[:39-distance]]
        if distance == 2:
            assert len(edges) == 8
            assert set(i for i, _ in edges).isdisjoint(j for _, j in edges)
            print("overlaps at distance 2", edges)
        else:
            assert not edges


if __name__ == "__main__":
    main()
