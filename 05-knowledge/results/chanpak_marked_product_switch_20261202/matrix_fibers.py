"""Exact inverse by Hamiltonian path families. No quotient by vertex relabelling."""
from collections import Counter
from itertools import combinations, permutations


def path_masks(n):
    edge = {(i, j): 1 << (i*(n-1) + j - (j > i))
            for i in range(n) for j in range(n) if i != j}
    return [sum(edge[i, j] for i, j in zip(p, p[1:])) for p in permutations(range(n))]


def realize_family(n, paths, family):
    """Yield every loopless matrix with exactly the given path family, once."""
    allowed = (1 << (n*(n-1))) - 1
    forced = 0
    for p in family:
        forced |= paths[p]
    forbidden = [m & ~forced for i, m in enumerate(paths) if i not in family]
    if 0 in forbidden:
        return
    extra = allowed ^ forced
    sub = extra
    while True:
        if all(f & ~sub for f in forbidden):
            yield forced | sub
        if sub == 0:
            return
        sub = (sub - 1) & extra


def is_tournament(n, mask):
    def bit(i, j):
        return (mask >> (i*(n-1) + j - (j > i))) & 1
    return all(bit(i, j) + bit(j, i) == 1 for i, j in combinations(range(n), 2))


def verify():
    for n in range(1, 4):
        paths = path_masks(n)
        hist = Counter()
        seen = set()
        for size in range(len(paths)+1):
            for family in combinations(range(len(paths)), size):
                for m in realize_family(n, paths, frozenset(family)):
                    assert m not in seen
                    seen.add(m)
                    assert tuple(i for i, p in enumerate(paths) if p & ~m == 0) == family
                    hist[size] += 1
        assert len(seen) == 1 << (n*(n-1))
        print(f'order {n}, all exact families recovered: {sorted(hist.items())}')

    n, paths = 4, path_masks(4)
    actual, tour = Counter(), Counter()
    by_family = Counter()
    for m in range(1 << (n*(n-1))):
        family = tuple(i for i, p in enumerate(paths) if p & ~m == 0)
        actual[len(family)] += 1
        if is_tournament(n, m):
            tour[len(family)] += 1
        by_family[family] += 1
    for family, multiplicity in by_family.items():
        if len(family) == 7:
            assert len(list(realize_family(n, paths, frozenset(family)))) == multiplicity
    assert sum(tour.values()) == 64 and tour[7] == 0
    print(f'order four: {actual[7]} labelled loopless matrices of height seven, 0 tournaments')
    print('order-four tournament histogram:', sorted(tour.items()))


if __name__ == '__main__':
    verify()
