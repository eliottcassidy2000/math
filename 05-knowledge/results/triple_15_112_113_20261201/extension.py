"""Independent permutation replay of two 113-to-791 one-vertex insertions."""
from collections import Counter
from itertools import combinations, permutations
from math import isqrt


def add_apex(backward, apex_out):
    out = [set() for _ in range(10)]
    for i, j in combinations(range(9), 2):
        source, target = (j, i) if (i, j) in backward else (i, j)
        out[source].add(target)
    for vertex in range(9):
        if vertex in apex_out:
            out[9].add(vertex)
        else:
            out[vertex].add(9)
    return out


def count_insertions(out):
    slots = Counter()
    repaired = 0
    for order in permutations(range(9)):
        pairs = list(zip(order, order[1:]))
        gaps = [(u, v) for u, v in pairs if v not in out[u]]
        if not gaps:
            valid = int(order[0] in out[9]) + int(9 in out[order[-1]])
            valid += sum(9 in out[u] and v in out[9] for u, v in pairs)
            slots[valid] += 1
        elif len(gaps) == 1:
            u, v = gaps[0]
            repaired += 9 in out[u] and v in out[9]
    inherited = sum(k * count for k, count in slots.items())
    return sum(slots.values()), inherited, repaired, slots


def test():
    backward = {(1, 5), (1, 6), (3, 6), (6, 7), (7, 8)}
    out = add_apex(backward, {0, 4, 5, 6, 7, 8})
    h, inherited, repaired, slots = count_insertions(out)
    assert slots == {2: 20, 3: 77, 4: 16}
    assert (h, inherited, repaired) == (113, 335, 456)
    assert inherited + repaired == 7 * 113
    print('113 old paths. Insertion slots:', dict(sorted(slots.items())))
    print('335 child paths preserve an old path; 456 require the apex to repair a gap.')

    word = '110111111111111110001111111111111110'
    backward = {pair for pair, bit in zip(combinations(range(9), 2), word) if bit == '0'}
    strong = add_apex(backward, {0, 2, 4, 7, 8})
    h, inherited, repaired, slots = count_insertions(strong)
    assert (h, inherited + repaired) == (113, 791)
    for cycle in [(0, 1, 4, 5, 6, 8, 7, 2, 3), (0, 1, 3, 5, 8, 7, 2, 4, 6, 9)]:
        assert set(cycle) == set(range(len(cycle)))
        assert all(v in strong[u] for u, v in zip(cycle, cycle[1:] + (0,)))
    print('Strong witness counts:', h, inherited, repaired, dict(sorted(slots.items())))


    # Compress the two nonempty runs to a marker before vertex 2 and a
    # terminal marker. Every old vertex except 2 beats the marked vertex 7.
    for size, expected in [(9, [1, 5, 11, 17, 20, 14, 7]),
                           (10, [15, 49, 71, 71, 74, 91, 85, 69])]:
        assert strong[7] & set(range(size)) == {2}
        positions = [0] * (size - 2)
        for order in permutations(v for v in range(size) if v != 7):
            if order[-1] == 2:
                continue
            if all(v == 2 or v in strong[u] for u, v in zip(order, order[1:])):
                positions[order.index(2)] += 1
        assert positions == expected
        print('Two-run skeletons, order', size, 'by position of 2:', positions)

    prime_exponents = []
    for m in range(1, 25):
        lower = 75 * 2**m - 37
        if all(lower % d for d in range(2, isqrt(lower) + 1)):
            prime_exponents.append(m)
    assert prime_exponents == [1, 2, 3, 4, 8, 11, 12, 14, 15, 17, 20, 24]
    print('Prime exponents through 24:', prime_exponents)

    for word, expected in [('110011111111111', (11, 200, 14593)),
                           ('111101101111111', (37, 352, 25031)),
                           ('110001100111111', (41, 416, 29683))]:
        arcs = {pair if bit == '1' else pair[::-1]
                for pair, bit in zip(combinations(range(6), 2), word)}
        h = []
        for mask in range(64):
            vertices = (v for v in range(6) if mask & (1 << v))
            h.append(sum(all(arc in arcs for arc in zip(p, p[1:])) for p in permutations(vertices)))
        c = sum(count * h[63 ^ mask] for mask, count in enumerate(h))
        lower = 75 * c - 37 * h[-1]
        assert (h[-1], c, lower) == expected
        assert all(lower % d for d in range(2, isqrt(lower) + 1))
        print('Nontransitive input:', h[-1], c, lower, 7 * lower)


if __name__ == '__main__':
    test()
