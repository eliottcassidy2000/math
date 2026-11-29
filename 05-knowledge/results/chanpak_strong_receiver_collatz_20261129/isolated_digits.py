"""Physical single-arc switches on subsets of the eleven additive residues."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations

P = 11


def rows(points, mask):
    wins = {d if mask >> (d-1) & 1 else P-d for d in range(1, 6)}
    return tuple(sum(1 << j for j, b in enumerate(points) if (b-a) % P in wins)
                 for a in points)


@cache
def census(graph):
    orderings = permutations(range(len(graph)))
    height = 0
    canonical = None
    for perm in orderings:
        height += all(graph[i] >> j & 1 for i, j in zip(perm, perm[1:]))
        code = sum(((graph[i] >> j) & 1) << k
                   for k, (i, j) in enumerate(combinations(perm, 2)))
        canonical = code if canonical is None else min(code, canonical)
    return height, canonical


def affine_class(points):
    return min(tuple(sorted((a*x+b) % P for x in points))
               for a in range(1, P) for b in range(P))


def switches(size):
    subsets = {affine_class(s) for s in combinations(range(P), size)}
    counts = Counter()
    for s in subsets:
        mult = Counter(min(b-a, P-b+a) for a, b in combinations(s, 2))
        signs = [1 << (d-1) for d, count in mult.items() if count == 1]
        for mask in range(32):
            for sign in signs:
                if not mask & sign:
                    endpoints = (census(rows(s, m))[0] for m in (mask, mask | sign))
                    counts[tuple(sorted(endpoints))] += 1
    return counts


if __name__ == '__main__':
    for size in (4, 5, 6):
        pairs = switches(size)
        print(size, 'height pairs with gain two',
              sorted((p, count) for p, count in pairs.items() if p[1]-p[0] == 2))
        if size == 6:
            print('all six-site isolated switches', sorted(pairs.items()))
            assert {h % 4 for p in pairs for h in p} == {1}
    points = (0, 1, 2, 3, 5)
    for mask in (18, 2, 26, 10, 3, 11):
        print(points, mask, census(rows(points, mask)))
    assert [census(rows(points, m)) for m in (18, 2, 26, 10)] == [
        (11, 12), (9, 10), (9, 8), (9, 8)]
    original = (2, 0, 5, 3, 1)
    assert rows(original, 21) == (14, 28, 24, 16, 1)
    assert rows(original, 29) == (14, 28, 8, 16, 5)
