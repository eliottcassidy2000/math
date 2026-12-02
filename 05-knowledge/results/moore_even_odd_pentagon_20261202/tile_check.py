"""All ten-vertex unions of two disjoint pentagons with a girth-five matching."""
from collections import Counter
from itertools import combinations, permutations
from fractions import Fraction

from contacts_check import expected_shapes


def pair(a, b):
    return (a, b) if a < b else (b, a)


def cycle_edges(vertices):
    return {pair(vertices[i - 1], vertices[i]) for i in range(len(vertices))}


pentagon = tuple(range(5))
sides = cycle_edges(pentagon)
dihedral = [tuple((a + step * i) % 5 for i in pentagon)
            for a in pentagon for step in (1, -1)]


def marked_orbit(matching):
    return {tuple(sorted((left[a], right[b]) for a, b in matching))
            for left in dihedral for right in dihedral}


def ordered_pentagons(vertices, edges):
    for order in permutations(vertices):
        if cycle_edges(order) <= edges:
            yield order


def inspect(matching):
    edges = sides | cycle_edges(tuple(range(5, 10))) | {(a, 5 + b) for a, b in matching}
    vertices = set(range(10))
    decompositions = set()
    signs = Counter()
    for half in combinations(range(10), 5):
        if 0 not in half:
            continue
        rest = sorted(vertices.difference(half))
        left = list(ordered_pentagons(half, edges))
        right = list(ordered_pentagons(rest, edges))
        for p in left:
            for q in right:
                decompositions.add(half)
                for image in (p + q, q + p):
                    if all(pair(image[a], image[b + 5]) in edges for a, b in matching):
                        flips = sum(image[a] > image[b] for a, b in edges)
                        signs[flips % 2] += 1
    assert signs[0] and signs[1] in (0, signs[0])
    return (sum(signs.values()), signs[1], len(decompositions))


def classify():
    known = set()
    results = {}
    valid = Counter()
    for j in range(6):
        for left in combinations(pentagon, j):
            for right in permutations(pentagon, j):
                matching = tuple(zip(left, right))
                if any(pair(a, c) in sides and pair(b, d) in sides
                       for (a, b), (c, d) in combinations(matching, 2)):
                    continue
                valid[j] += 1
                if matching in known:
                    continue
                known.update(marked_orbit(matching))
                shape = (j, sum(set(e) <= set(left) for e in sides),
                         sum(set(e) <= set(right) for e in sides))
                assert shape not in results
                results[shape] = inspect(matching)
    assert len(known) == sum(valid.values())
    assert len(results) == 10
    return valid, results


def parity_totals(d, fixed_sheets, signatures):
    totals = Counter()
    vertex_sets_per_base = Counter()
    for (mask, port_edges), count in expected_shapes(d, fixed_sheets).items():
        on_base = sum((mask >> i) & (mask >> j) & 1 for i, j in sides)
        shape = (mask.bit_count(), on_base, port_edges.bit_count())
        _, negative, decompositions = signatures[shape]
        parity = 'odd' if negative else 'even'
        totals[parity] += count
        vertex_sets_per_base[parity] += Fraction(count, 2 * decompositions)
    return totals, vertex_sets_per_base


def check_totals(signatures):
    for d, f in [(3, 1), (7, 5)]:
        totals, _ = parity_totals(d, f, signatures)
        assert (totals['even'], totals['odd']) == ((1, 0) if d == 3 else (605, 204))
        print(f'Degree {d} partners per pentagon: {totals["even"]} even, {totals["odd"]} odd')
    bases = 58_094_400
    for f in range(56):
        totals, unmarked = parity_totals(57, f, signatures)
        assert totals == {'even': 2_316_600 + f, 'odd': 55_346_599 - f}
        # The affine identities can be summed over bases with different f.
        assert unmarked['even'] == Fraction(2_316_600, 2) + Fraction(f, 12)
        assert unmarked['odd'] == Fraction(55_346_324, 2) + Fraction(275 + 3*f, 4)
        assert bases * (unmarked['odd'] - 9 * unmarked['even']) == 1_002_043_044_802_800
    print('Degree 57: E(C)=2316600+f, O(C)=55346599-f; O-9E=1002043044802800')


if __name__ == '__main__':
    valid, results = classify()
    print('girth-five labeled matchings by size:', sorted(valid.items()))
    print('contacts C-edges D-edges  |Aut|  negative  decompositions')
    for shape, signature in sorted(results.items()):
        print(*shape, '   ', *signature)
    check_totals(results)
