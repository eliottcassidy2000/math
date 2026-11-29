"""Check the three one-vertex exclusions and the eight-site height 211."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import json


def apex_cycles(word):
    return sum(1 if j == i + 1 else 1 << (j - i - 2)
               for i, j in combinations(range(len(word)), 2)
               if word[i] and not word[j])


def apex_test(q):
    target = q * (q + 1) // 2
    words = 0
    length = 2
    while length == 2 or (1 << (length - 3)) <= target:
        for middle in product((0, 1), repeat=length - 2):
            assert apex_cycles((1, *middle, 0)) != target
            words += 1
        length += 1
    return words


def witness():
    nodes = range(8)
    reversed_pairs = {(0, 5), (0, 6), (0, 7), (3, 6), (5, 7)}
    arcs = {(j, i) if (i, j) in reversed_pairs else (i, j)
            for i, j in combinations(nodes, 2)}
    cycles = []
    for size in (3, 5, 7):
        for seq in permutations(nodes, size):
            if min(seq) == seq[0] and all(e in arcs for e in zip(seq, seq[1:] + seq[:1])):
                cycles.append(frozenset(seq))
    inventory = Counter(map(len, cycles))
    pairs = Counter(tuple(sorted((len(a), len(b)))) for a, b in combinations(cycles, 2)
                    if a.isdisjoint(b))
    feedback_pairs = [p for p in combinations(nodes, 2) if all(set(p) & c for c in cycles)]
    h = sum(all(e in arcs for e in zip(seq, seq[1:])) for seq in permutations(nodes))
    assert (inventory, pairs, feedback_pairs, h) == (
        {3: 14, 5: 45, 7: 28}, {(3, 3): 7, (3, 5): 2}, [(0, 6)], 211)
    return inventory, pairs, feedback_pairs, h


def tournament_rows(n, code):
    rows = [0] * n
    for bit, (u, v) in enumerate(combinations(range(n), 2)):
        if (code >> bit) & 1:
            rows[u] |= 1 << v
        else:
            rows[v] |= 1 << u
    return rows


def core_inventory():
    """Compute the packing sidecar on the inherited, complete strong inventory."""
    path = (Path(__file__).resolve().parents[3] / '04-computation' / 'experiments' /
            'h_spectrum_multiplicities_20261021' / 'audit_S50' / 'inventory_375.json')
    profiles = Counter()
    intersect, common = {1}, {1}
    min_tri_pairs = {}
    for size, rows in json.loads(path.read_text())['orders'].items():
        n = int(size)
        for code, height, *_ in rows:
            if height > 211 or (height != 211 and height in common):
                continue
            out = tournament_rows(n, int(code))
            triangles = [(1 << i) | (1 << j) | (1 << k) for i, j, k in combinations(range(n), 3)
                         if (out[i] >> j) & 1 == (out[j] >> k) & 1 == (out[k] >> i) & 1]
            if all(a & b for a, b in combinations(triangles, 2)):
                intersect.add(height)
                if any(all(t & (1 << p) for t in triangles) for p in range(n)):
                    common.add(height)
            if height != 211:
                continue
            cycles = []

            def visit(start, vertex, used):
                if used.bit_count() >= 3 and used.bit_count() % 2 and out[vertex] & (1 << start):
                    cycles.append(used)
                options = out[vertex] & ~((1 << (start + 1)) - 1) & ~used
                while options:
                    step = options & -options
                    options -= step
                    visit(start, step.bit_length() - 1, used | step)

            for start in range(n):
                visit(start, start, 1 << start)
            pairs = [(i, j) for i, j in combinations(range(len(cycles)), 2)
                     if not cycles[i] & cycles[j]]
            triples = sum(not mask & (cycles[i] | cycles[j])
                          for i, j in pairs for mask in cycles[j + 1:])
            tri_pairs = sum(cycles[i].bit_count() == cycles[j].bit_count() == 3
                            for i, j in pairs)
            assert n < 12 and 1 + 2*len(cycles) + 4*len(pairs) + 8*triples == height
            profiles[n, len(cycles), len(pairs), triples] += 1
            min_tri_pairs[n] = min(min_tri_pairs.get(n, tri_pairs), tri_pairs)
    orders = Counter()
    for (n, *_), count in profiles.items():
        orders[n] += count
    assert orders == {8: 20, 9: 25, 10: 4} and min_tri_pairs == {8: 7, 9: 4, 10: 11}
    assert min(p for n, c, p, t in profiles) == 8 and max(c for n, c, p, t in profiles) == 89
    assert profiles[9, 89, 8, 0] == 2
    assert intersect - common == {13, 49, 193}
    assert sorted(set(range(1, 211, 2)) - intersect)[:3] == [7, 21, 29]
    assert apex_cycles(tuple(map(int, '1110010100'))) == 384
    return orders, min_tri_pairs, sorted(profiles.items())


if __name__ == '__main__':
    for q in (2, 4, 14):
        print(q, q*q + q + 1, apex_test(q), "normalized words excluded")
    print(witness())
    print(core_inventory())
