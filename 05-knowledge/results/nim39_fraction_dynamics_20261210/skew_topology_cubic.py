"""Exact labeled topology and spectral checks for SKEW-TOPOLOGY-CUBIC.md."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb


def scc_sizes(rows):
    """Partition via mutual reachability in bitset Warshall closure."""
    reach = [out | (1 << i) for i, out in enumerate(rows)]
    for k, out in enumerate(reach):
        for i in range(len(rows)):
            if reach[i] >> k & 1:
                reach[i] |= out
    return tuple(sorted(Counter(reach).values()))


def switch(rows, sides):
    all_vertices = (1 << len(rows)) - 1
    return [out ^ (all_vertices ^ sides if sides >> i & 1 else sides)
            for i, out in enumerate(rows)]


def minors(rows):
    """Return the Pfaffian and characteristic-polynomial readers of induced sets."""
    @cache
    def pf(vertices):
        if not vertices:
            return 1
        first, *rest = vertices
        total = 0
        for pos, j in enumerate(rest):
            entry = 1 if rows[first] >> j & 1 else -1
            total += (-1)**pos * entry * pf(tuple(rest[:pos] + rest[pos + 1:]))
        return total

    def char(vertices, t):
        return sum(pf(z)**2 * t**(len(vertices) - k)
                   for k in range(0, len(vertices) + 1, 2)
                   for z in combinations(vertices, k))

    return pf, char


def diamond_count(rows):
    count = 0
    for four in combinations(range(len(rows)), 4):
        mask = sum(1 << vertex for vertex in four)
        scores = sorted((rows[vertex] & mask).bit_count() for vertex in four)
        count += scores in ([0, 2, 2, 2], [1, 1, 1, 3])
    return count


def six_census():
    n = 6
    all_sets = list(combinations(range(n), 4))
    root_pairs = list(combinations(range(1, n), 2))
    best = {}
    spectra = Counter()
    singular = Counter()
    topologies = Counter()
    for mask in range(1 << len(root_pairs)):
        # In each switching class vertex 0 is a source in precisely one representative.
        rows = [(1 << n) - 2] + [0] * (n - 1)
        for k, (i, j) in enumerate(root_pairs):
            a, b = (i, j) if mask >> k & 1 else (j, i)
            rows[a] |= 1 << b
        pf, _ = minors(rows)
        U = sum(pf(z)**2 for z in all_sets)
        V = pf(tuple(range(n)))**2
        D = (U - comb(n, 4)) // 8
        assert D == diamond_count(rows)
        p, q = U - 75, V - 5 * U + 250
        discr = -4 * p**3 - 27 * q**2
        assert discr >= 0
        spectra[p, q] += 32
        if discr == 0:
            singular[p, q] += 32
        for sides in range(1 << (n - 1)):
            variant = switch(rows, sides)
            sizes = scc_sizes(variant)
            best[sizes] = min(best.get(sizes, D), D)
            topologies[sizes] += 1
            # Degrees strictly separate successive strong components.
            by_degree = sorted(range(n), key=lambda v: -variant[v].bit_count())
            left = 0
            for a, v in enumerate(by_degree[:-1], 1):
                left |= 1 << v
                right = (1 << n) - 1 - left
                if all((variant[i] & right) == right for i in by_degree[:a]):
                    assert 4*p <= -3*max(0, a*(n-a)-5)**2
    assert sum(topologies.values()) == 2**15
    assert topologies[(6,)] == 22320
    assert all(D == sum((n-b)*(b-2) for b in sizes if b > 1)
               for sizes, D in best.items())
    assert (-60, 176) in spectra
    print('n=6: labeled tournaments, spectra, SCC partitions:',
          sum(spectra.values()), len(spectra), len(best))
    print('n=6: singular fibers and labeled counts:', sorted(singular.items()))


def cusp_checks():
    residues = {1, 2, 4}
    paley = [sum(1 << j for j in range(7) if (j-i) % 7 in residues)
             for i in range(7)]
    extension = [out | (1 << 7) for out in paley] + [0]
    for n, rows in ((7, paley), (8, extension)):
        apex_extension = extension if n % 2 else rows
        d = n // 2
        _, local = minors(apex_extension)
        _, exterior = minors(rows)
        all_vertices = tuple(range(n))
        for k in range(n + 1):
            for I in combinations(all_vertices, k):
                other = tuple(i for i in all_vertices if i not in I)
                marked = (*I, 7) if n % 2 else I
                for t in (-1, 0, 2):
                    base = t*t + 7
                    assert exterior(other, t)*base**max(0, k-d) == (
                        local(marked, t)*base**max(0, d-k))
        hist = Counter(scc_sizes(switch(rows, sides)) for sides in range(1 << (n-1)))
        assert hist == {(n,): 2**(n-1)-2*n, (1, n-1): 2*n}
        print(f'n={n}: switching-class component histogram {dict(hist)}; all deletions passed')


def completion_check(n, missing):
    """Recover every border from the retained games, without knowing the deleted rows."""
    modulus = n + missing - 1
    residues = {x*x % modulus for x in range(1, modulus)}
    matrix = [[int(j != i) * (1 if (j-i) % modulus in residues else -1)
               for j in range(n)] for i in range(n)]
    gram = [[sum(matrix[i][k]*matrix[k][j] for k in range(n))
             + modulus*(i == j) for j in range(n)] for i in range(n)]
    patterns = list(product((-1, 1), repeat=missing))
    inner = {(x, y): sum(a*b for a, b in zip(x, y)) for x in patterns for y in patterns}

    def borders(rows):
        i = len(rows)
        if i == n:
            yield rows
            return
        for row in patterns:
            if all(inner[row, prev] == gram[i][j] for j, prev in enumerate(rows)):
                yield from borders([*rows, row])

    pairs = list(combinations(range(missing), 2))
    count = 0
    for border in borders([]):
        candidates = 0
        for orientations in product((-1, 1), repeat=len(pairs)):
            block = [[0]*missing for _ in range(missing)]
            for (i, j), sign in zip(pairs, orientations):
                block[i][j], block[j][i] = sign, -sign
            full = [r + list(b) for r, b in zip(matrix, border)]
            full.extend([[-b[i] for b in border] + r for i, r in enumerate(block)])
            if all(sum(a*b for a, b in zip(full[i], full[j])) == modulus*(i == j)
                   for i in range(len(full)) for j in range(i+1)):
                candidates += 1
        assert candidates == 1
        count += candidates
    assert count == {2: 8, 3: 48}[missing]
    print(f'n={n}: {count} conference completions with {missing} labeled new vertices')


if __name__ == '__main__':
    six_census()
    cusp_checks()
    completion_check(6, 2)
    completion_check(9, 3)
