"""Exact replay for tournament covers, marked spectra and Hamilton readouts."""
import json
import re
from collections import Counter
from itertools import combinations
from math import factorial
from pathlib import Path

import numpy as np
import sympy as sp


def make_rows(n, entries):
    rows = [0] * n
    for (a, b), forward in zip(combinations(range(n), 2), entries, strict=True):
        if not forward:
            a, b = b, a
        rows[a] |= 1 << b
    return rows


def adjacency(rows):
    n = len(rows)
    return sp.Matrix(n, n, lambda i, j: (rows[i] >> j) & 1)


def path_totals(rows):
    n = len(rows)
    # Even the two-path sum is at most (n+1)n!: concatenate any permutation at each cut.
    assert (n + 1) * factorial(n) < 2**64
    subsets = np.arange(1 << n, dtype=np.int32)
    size = np.fromiter((m.bit_count() for m in range(1 << n)), dtype=np.uint8)
    paths = np.zeros((n, 1 << n), dtype=np.uint64)
    for j in range(n):
        paths[j, 1 << j] = 1
    for k in range(2, n + 1):
        layer = subsets[size == k]
        for j in range(n):
            ending = layer[(layer & (1 << j)) != 0]
            previous = ending ^ (1 << j)
            for i in range(n):
                if rows[i] & (1 << j):
                    paths[j, ending] += paths[i, previous]
    h = paths.sum(axis=0)
    h[0] = 1
    return int(h[-1]), int(np.sum(h * h[::-1]))


def cover(rows, signs, sheets):
    permutations = [tuple(range(sheets))] * len(rows)
    for i, permutation in signs.items():
        permutations[i] = permutation
    return [
        sum(1 << (sheets*j + permutations[i][s])
            for j in range(len(rows)) if row & (1 << j))
        for i, row in enumerate(rows) for s in range(sheets)
    ]


def prime_counts(rows, bound):
    # The recurrence also sees repeated eigenvalues with their algebraic multiplicities.
    coeff = list(map(int, adjacency(rows).charpoly().all_coeffs()))
    n = len(rows)
    power = [n]
    for m in range(1, bound + 1):
        if m <= n:
            power.append(-m * coeff[m] - sum(coeff[j]*power[m-j] for j in range(1, m)))
        else:
            power.append(-sum(coeff[j]*power[m-j] for j in range(1, n + 1)))
    primitive = [0]
    for m in range(1, bound + 1):
        total = power[m] - sum(d * primitive[d] for d in sp.divisors(m) if d < m)
        assert total >= 0 and total % m == 0
        primitive.append(total // m)
    return primitive


def test_small():
    totals = []
    for mask, first, second, h_expected in [(73, 0, 1, 13), (83, 0, 5, 17)]:
        rows = make_rows(6, (not (mask >> k) & 1 for k in range(15)))
        a = adjacency(rows)
        assert a.charpoly().all_coeffs() == [1, 0, 0, -4, -3, -2, 0]
        assert path_totals(rows)[0] == h_expected
        assert a.minor_submatrix(first, first).charpoly().all_coeffs() == [1, 0, 0, -1, 0, 0]
        assert a.minor_submatrix(second, second).charpoly().all_coeffs() == [1, 0, 0, -2, -1, 0]
        double = cover(rows, {first: (1, 0), second: (1, 0)}, 2)
        triple = cover(rows, {first: (1, 0, 2), second: (0, 2, 1)}, 3)
        prime, double_prime, triple_prime = [prime_counts(x, 90) for x in (rows, double, triple)]
        trans, thirds, identity = [[0]*91 for _ in range(3)]
        for m in range(1, 91):
            old_trans = trans[m//2] if m % 2 == 0 else 0
            old_thirds = thirds[m//3] if m % 3 == 0 else 0
            assert (double_prime[m]-old_trans) % 2 == 0
            trans[m] = prime[m] - (double_prime[m]-old_trans)//2
            assert (triple_prime[m]-trans[m]-old_trans-old_thirds) % 3 == 0
            identity[m] = (triple_prime[m]-trans[m]-old_trans-old_thirds)//3
            thirds[m] = prime[m]-identity[m]-trans[m]
            assert min(identity[m], trans[m], thirds[m]) >= 0
        split = identity[3], trans[3], thirds[3]
        assert split == ((0, 3, 1) if mask == 73 else (1, 1, 2))
        direct = Counter()
        for a, b, c in combinations(range(6), 3):
            if len({(rows[i] & ((1 << a) | (1 << b) | (1 << c))).bit_count()
                    for i in (a, b, c)}) == 1:
                direct[len({a, b, c} & {first, second})] += 1
        assert tuple(direct[i] for i in range(3)) == split
        totals.append([triple_prime[k] for k in (3, 27, 90)])
        print("six-site", mask, "H", h_expected, "triangle monodromies", split,
              "cubic prime counts at 3,27,90", totals[-1])
    assert totals == [[3, 517880, 7314883349868628037545], [4, 521426, 7314883631130632273979]]
    characters = sp.Matrix([[1, 1, 1], [2, 0, 2], [3, 1, 0]])
    gram = characters * sp.diag(1, 3, 2) * characters.T / 6
    assert gram == sp.Matrix([[1, 1, 1], [1, 2, 1], [1, 1, 2]]) and gram.det() == 1


def test_large():
    old = Path(__file__).resolve().parents[1] / 'ihara_mizuno_sato_marked_heights_20261130/replay.js'
    records = json.loads(re.search(r'const data19=(\[.*?\]);', old.read_text())[1])
    actual = []
    for record in records:
        rows = make_rows(19, (bit == '1' for bit in record))
        assert all((a & b).bit_count() == (9 if i == j else 4)
                   for i, a in enumerate(rows) for j, b in enumerate(rows))
        trans = 0
        for subset in combinations(range(19), 5):
            mask = sum(1 << i for i in subset)
            trans += len({(rows[i] & mask).bit_count() for i in subset}) == 5
        actual.append((*path_totals(rows), trans))
    assert actual == [(1172695746915, 40498536819492, 342), (1172732961771, 40499273649276, 360)]
    print("nineteen-site (Hamilton paths, two-path count, transitive fives)", actual)


if __name__ == '__main__':
    test_small()
    test_large()
