"""Physical contact measurements, hidden modules, and the two-newcomer flip."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import isqrt

from sympy import Matrix

from chan_pak_berggren_children import mark, cost
from chan_pak_triangular_lattice import board, profile
from chan_pak_consecutive_tripling import paths

MASKS = [1, 3, 7, 6, 14, 10, 11, 9, 13, 12, 28, 24, 26, 18, 19]
LABELS = [8, 1, 15, 10, 6, 3, 13, 12, 4, 5, 11, 14, 2, 7, 9]


def row(mask):
    x = [mask >> j & 1 for j in range(5)]
    return [1]+x+[a*b for a, b in combinations(x, 2)]


def readings(t):
    c = profile(t)
    coef = c[:5]+[sum(c[5:])-sum(c[1:5])]+[-w for w in c[5:]]
    return tuple(sum(u*v for u, v in zip(row(i), coef)) for i in range(32))


def probe(t, i, j, reverse=False):
    # First newcomer beats i, second beats j. The first wins their arc initially.
    return paths(mark(mark(t, 1 << i), (1 << j) | (int(reverse) << len(t))))


def census():
    groups = defaultdict(list)
    for code in range(1024):
        t = tuple(board(5, code))
        groups[readings(t)].append(t)
    assert Counter(map(len, groups.values())) == {1: 840, 2: 92}
    kinds = Counter()
    for g in groups.values():
        if len(g) == 1:
            continue
        t, u = g
        s = [i for i in range(5) if t[i] != u[i]]
        m = sum(1 << i for i in s)
        assert all(t[i] ^ u[i] == m ^ (1 << i) for i in s)
        assert all(t[i] & ~m == t[s[0]] & ~m for i in s)
        assert all((t[i] & m).bit_count() == len(s)//2 for i in s)
        kinds[len(s)] += 1
        i, j = s[:2]
        assert probe(t, i, j) != probe(u, i, j)
    assert kinds == {3: 80, 5: 12}
    return list(groups)


def compression(vectors):
    # Unresolved pairs as bitsets, so an entire set of tests is an AND.
    pairs = list(combinations(vectors, 2))
    equal = []
    for j in range(32):
        a = bytearray((len(pairs)+7)//8)
        for i, (s, t) in enumerate(pairs):
            if s[j] == t[j]:
                a[i//8] |= 1 << (i % 8)
        equal.append(int.from_bytes(a, 'little'))

    def fails(indices):
        mask = equal[indices[0]]
        for j in indices[1:]:
            mask &= equal[j]
        return bool(mask)

    def walks(i, depth, left):
        if depth == 0:
            return bool(left)
        return all(walks(j, depth-1, left & equal[j])
                   for j in (i ^ (1 << b) for b in range(5)))

    # Relabel, optionally take the converse, and put the first test at 0, 1 or 3.
    for start in (0, 1, 3):
        assert all(fails((start,)+rest)
                   for rest in combinations([i for i in range(32) if i != start], 4))
        assert walks(start, 5, equal[start])
    assert not fails([3, 5, 10, 13, 19, 20])
    assert [i for i in range(9) if not fails(MASKS[i:i+7])] == [6]
    assert all((i ^ j).bit_count() == 1 for i, j in zip(MASKS, MASKS[1:]))
    assert all(isqrt(i+j)**2 == i+j for i, j in zip(LABELS, LABELS[1:]))
    mat = Matrix([row(j) for j in MASKS]+[[0]+[1]*15])
    inv = mat.inv()
    weights = 6*inv[0, :]-sum((inv[j, :] for j in range(1, 6)), 0*inv[0, :])
    assert list(weights)[:-1] == [28, 1, -10, 9, -19, 9, 9, -19, -10, 29, -20, 19, -19, 19, -20]
    print(len(vectors), "responses. Six free tests or seven consecutive tests.")


def shell():
    for reverse in (False, True):
        # 012 form a directed triangle, 3 denotes a run of the host, 45 are new.
        t = (42, 28, 57, 48, 33, 2)
        if reverse:
            t = t[:4]+(t[4] ^ 32, t[5] ^ 16)
        coeff = []
        for r in range(4):
            orders = set(permutations((0, 1, 2, 4, 5)+(3,)*r))
            coeff.append(sum(all(t[i] >> j & 1 for i, j in zip(a, a[1:])) for a in orders))
        assert coeff == [11+2*reverse, 29+2*reverse, 21, 4], coeff
        print("Run coefficients", coeff)
    for n, prime, cofactor in [(4, 467, 67), (6, 3491, 499), (10, 245411, 35059)]:
        m = 4*3**n+9*2**n
        assert m-1 == prime and m+1 == 7*cofactor
        for p in (prime, cofactor):
            assert all(p % j for j in range(2, isqrt(p)+1))
    for core, wins, word, target in [
        ((6, 12, 8, 1), 4, 3, 67),
        ((2, 4, 1), 1, 69, 499),
        ((6, 60, 56, 49, 33, 1), 28, 247, 35059),
    ]:
        bits = bin(word)[2:]
        k = len(bits)
        chain = tuple((1 << (len(core)+k))-(2 << i) for i in range(k))
        old = chain+tuple(row << k for row in core)
        apex = (wins << k) | int(bits[::-1], 2)
        assert paths(mark(old, apex)) == target
        print("Cofactor", target, "core count", paths(core), "cost", cost(word))
    for k in range(1, 6):
        q = 7**k
        def h(n):
            return (4*pow(3, n, 7*q)+9*pow(2, n, 7*q)+1) % (7*q)
        assert {h(4+6*i) for i in range(q)} == set(range(0, 7*q, 7))
        assert {h(6+6*i) % 49 for i in range(q)} == {14}


if __name__ == "__main__":
    compression(census())
    shell()
