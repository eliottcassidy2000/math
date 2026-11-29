"""Finite checks of matching terms, transitive profiles and the span-eleven move."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial


def matching_masks(vertices, edge_index):
    if not vertices:
        yield 0
        return
    i, *other = vertices
    for j in other:
        for mask in matching_masks([v for v in other if v != j], edge_index):
            yield mask | (1 << edge_index[i, j])


def tournament_rows(n, edge_mask, pairs):
    rows = [0] * n
    for bit, (i, j) in enumerate(pairs):
        if edge_mask >> bit & 1:
            i, j = j, i
        rows[i] |= 1 << j
    return rows


def hamilton(rows):
    n = len(rows)
    dp = [[0] * n for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = 1
    for s in range(1, 1 << n):
        for i, paths in enumerate(dp[s]):
            if not paths:
                continue
            left = rows[i] & ~s
            while left:
                bit = left & -left
                left -= bit
                dp[s | bit][bit.bit_length()-1] += paths
    return sum(dp[-1])


def kernel(n, pairs):
    # Fix the spin at the last site to zero.
    for spins in range(1 << (n-1)):
        for flip in (0, 1):
            if (spins.bit_count() + (n//2)*flip) % 2:
                continue
            yield sum(((flip ^ (spins >> i) ^ (spins >> j)) & 1) << bit
                      for bit, (i, j) in enumerate(pairs))


def six_sites():
    pairs = list(combinations(range(6), 2))
    terms = list(matching_masks(range(6), dict(zip(pairs, range(15)))))
    # Fixed permutation signs have no effect on profile equality.
    def profile(mask):
        return sum(((term & mask).bit_count() % 2) << j
                   for j, term in enumerate(terms))

    counts = Counter()
    representative = {}
    transitive = set()
    for mask in range(1 << 15):
        key = profile(mask)
        counts[key] += 1
        representative.setdefault(key, mask)
        rows = tournament_rows(6, mask, pairs)
        if sorted(row.bit_count() for row in rows) == list(range(6)):
            transitive.add(key)
    assert len(counts) == 1024 and set(counts.values()) == {32}
    intersections = Counter((u & v).bit_count() for u, v in combinations(terms, 2))
    assert intersections == {0: 60, 1: 45}
    print("Six-site profiles, fiber size, term-pair types:", len(counts), 32, intersections)
    assert len(transitive) == 120
    edge_bit = {edge: 1 << j for j, edge in enumerate(pairs)}
    seam_counts = Counter()
    base_key = 0
    for j, term in enumerate(terms):
        matching = [edge for bit, edge in enumerate(pairs) if term >> bit & 1]
        crossings = sum(a < b < c < d for (a, c), (b, d) in combinations(matching, 2))
        base_key |= (crossings % 2) << j
    split = {key for key in counts if abs(15 - 2 * (key ^ base_key).bit_count()) == 7}
    assert len(split) == 120
    destinations = set()
    for key, mask in representative.items():
        rows = tournament_rows(6, mask, pairs)
        neighbors = [set() for _ in range(6)]
        for u, v in pairs:
            outsiders = [z for z in range(6) if z != u and z != v]
            opposite = [z for z in outsiders if (rows[u] ^ rows[v]) >> z & 1]
            difference = sum(edge_bit[tuple(sorted((w, z)))]
                             for w in (u, v) for z in opposite)
            coherent = len(opposite) in (0, len(outsiders))
            assert (profile(mask ^ difference) == key) == coherent
            if coherent:
                neighbors[u].add(v)
                neighbors[v].add(u)
        assert max(map(len, neighbors)) <= 2
        unseen = set(range(6))
        has_cycle = False
        while unseen:
            component = {unseen.pop()}
            todo = list(component)
            while todo:
                fresh = neighbors[todo.pop()] & unseen
                todo.extend(fresh)
                unseen.difference_update(fresh)
                component.update(fresh)
            if all(len(neighbors[w]) == 2 for w in component):
                assert len(component) == 6
                has_cycle = True
        assert has_cycle == (key in transitive)
        if has_cycle:
            two_steps = {v for w in neighbors[0] for v in neighbors[w]}
            flip = sum(edge_bit[edge] for edge in combinations(sorted(two_steps), 2))
            destinations.add(profile(mask ^ flip))
        seam_counts[sum(map(len, neighbors)) // 2,
                    sum(bool(adjacent) for adjacent in neighbors)] += 1
    assert destinations == split
    assert seam_counts == {(0, 0): 304, (2, 3): 240, (2, 4): 360, (6, 6): 120}
    print("Six-site profiles by coherent pairs, nonisolated sites:", sorted(seam_counts.items()))
    clique = sum(edge_bit[edge] for edge in combinations((0, 2, 4), 2))
    path_counts = Counter(hamilton(tournament_rows(6, clique ^ cut, pairs))
                          for cut in kernel(6, pairs))
    assert path_counts == {13: 12, 17: 6, 31: 12, 45: 2}
    assert hamilton(tournament_rows(6, clique, pairs)) == 13
    print("Path counts per profile with eleven terms against four:", sorted(path_counts.items()))


def coherent_distribution(n):
    moments = [
        Fraction(factorial(n) // factorial(n-r) * comb(n-1, r) * 2**r,
                 2**(comb(n, 2) - comb(n-r, 2))) for r in range(n)
    ]
    moments.append(Fraction(factorial(n-1), 2**comb(n-1, 2)))
    return [sum((-1)**(r-j) * comb(r, j) * moments[r] for r in range(j, n+1))
            for j in range(n+1)]


def forest_moments():
    for n in range(4, 32):
        distribution = coherent_distribution(n)
        assert sum(distribution) == 1 and min(distribution) >= 0
        support = {j for j, mass in enumerate(distribution) if mass}
        assert support == {n} | {n-k for k in range(4, n+1) if k != 5}
    assert [coherent_distribution(n)[0] for n in range(3, 8)] == [
        0, Fraction(1, 4), 0, Fraction(19, 64), Fraction(85, 256)
    ]


def alternating_circle():
    def sign(i, j):
        return -1 if i % 2 == j % 2 == 0 else 1  # Ordered i < j.

    @lru_cache(None)
    def pfaffian(sites):
        if not sites:
            return 1
        return sum((-1)**(j-1) * sign(sites[0], sites[j]) *
                   pfaffian(sites[1:j] + sites[j+1:]) for j in range(1, len(sites)))

    pell = [1, 1]
    for m in range(2, 10):
        pell.append(2 * pell[-1] + pell[-2])
        n = 2*m
        assert pfaffian(tuple(range(n))) == pell[m]
        if m < 3:
            continue
        codegrees = Counter()
        for quartet in combinations(range(n), 4):
            if abs(pfaffian(quartet)) == 3:
                codegrees.update(combinations(quartet, 2))
        for i, j in combinations(range(n), 2):
            if (j-i) % 2 == 0:
                t = (j-i)//2
                expected = t*(m-t)
            else:
                s = (j-i-1)//2
                expected = comb(m, 2) - s*(m-1-s)
            assert codegrees[i, j] == expected
            assert (expected == comb(m, 2)) == (j-i in (1, n-1))
    print("Standard alternating-clique Pfaffians at orders 2 to 18:", pell[1:])


def twelve_sites():
    n = 12
    pairs = list(combinations(range(n), 2))
    seam = 1 << pairs.index((0, 11))
    fiber = list(kernel(n, pairs))
    assert len(fiber) == len(set(fiber)) == 2048
    after = Counter()
    for mask in fiber:
        rows = tournament_rows(n, mask, pairs)
        if sorted(row.bit_count() for row in rows) != list(range(n)):
            continue
        assert hamilton(rows) == 1
        after[hamilton(tournament_rows(n, mask ^ seam, pairs))] += 1
    assert after == {1: 10, 1025: 2}
    assert 105**2 - 100**2 == 2**comb(5, 2) + 1 == 5**2 * 41
    print("Transitive members by H after flipping first/last:", after)
    for n in range(4, 48, 2):
        c = comb(n-1, 2)
        for overlap in range(n):
            t = max(0, comb(overlap, 2)-overlap)
            assert c - t >= n - 1


if __name__ == '__main__':
    six_sites()
    forest_moments()
    alternating_circle()
    twelve_sites()
