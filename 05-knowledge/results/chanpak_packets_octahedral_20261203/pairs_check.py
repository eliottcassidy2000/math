"""Exact Fano flag orbit and Hamilton path census. Requires NumPy."""
from collections import Counter
import csv
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, gcd, isqrt
from pathlib import Path
import sys

import numpy as np


def verify_plane():
    lines = {frozenset((t, (t + 1) % 7, (t + 3) % 7)) for t in range(7)}
    collineations = [p for p in permutations(range(7))
                     if all(frozenset(p[x] for x in line) in lines for line in lines)]
    flags = [(p, line) for line in lines for p in sorted(line)]
    slots = set(combinations(range(21), 2))
    sizes = []
    while slots:
        i, j = min(slots)
        def image(g, f):
            p, line = f
            return flags.index((g[p], frozenset(g[x] for x in line)))
        ordered = {(image(g, flags[i]), image(g, flags[j])) for g in collineations}
        orbit = {tuple(sorted(e)) for e in ordered}
        slots -= orbit
        sizes.append((len(orbit), (j, i) in ordered))
    assert len(collineations) == 168
    assert sorted(sizes) == [(21, True), (21, True), (84, False), (84, True)]
    print("Unordered flag orbit sizes, with a pair swap:", sorted(sizes))


def check_repairs():
    archive = Path(__file__).resolve().parents[1] / 'a000568_intransitivity_families_20261026' / 'data'
    with (archive / 'classes_n7.tsv').open() as f:
        assert max(int(r['H']) for r in csv.DictReader(f, delimiter='\t')) == 189
    edges = list(combinations(range(8), 2))

    @lru_cache(None)
    def height(mask):
        rows = [0] * 8
        for k, (u, v) in enumerate(edges):
            if mask & (1 << k):
                u, v = v, u
            rows[u] |= 1 << v

        @lru_cache(None)
        def suffix(v, remaining):
            if not remaining:
                return 1
            total = 0
            options = rows[v] & remaining
            while options:
                one = options & -options
                options -= one
                total += suffix(one.bit_length()-1, remaining ^ one)
            return total

        return sum(suffix(v, 255 ^ (1 << v)) for v in range(8))

    goals = {353: 361, 421: 441}
    witnesses = {h: [] for h in goals}
    with (archive / 'classes_n8.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            h = int(row['H'])
            if h in goals:
                mask = int(row['key'])
                assert height(mask) == h
                for i, edge in enumerate(edges):
                    if height(mask ^ (1 << i)) == goals[h]:
                        witnesses[h].append((mask, edge))
    assert [len(witnesses[h]) for h in goals] == [4, 16]
    assert (4587937, (0, 4)) in witnesses[353] and (17067042, (1, 4)) in witnesses[421]
    print("Order-eight physical corrections:", [(h, goals[h], len(hits)) for h, hits in witnesses.items()])


def prime_inverse():
    sources = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(sources / 'chanpak_absolute_entropy_27_31_33'))
    from tail_targets import kernels, profiles, representatives

    signatures = list(kernels(7))
    assert len(signatures) == 26
    assert [(k.h, k.response, k.endpoint, k.diff) for k in signatures if k.h < 15] == [(9, 9, 3, 2)]
    receivers = [(z[0], z[4], z[5]) for n in range(1, 8) for c in representatives(n, True)
                 for z in profiles(c) if z[5]]
    assert len(receivers) == 2719
    primes = {p for p in range(2, 675) if all(p%d for d in range(2,isqrt(p)+1))}
    admissible = set()
    for k in signatures:
        for h, r, s in set(receivers):
            value = k.h*h + k.response*r - k.endpoint*s
            if value in primes:
                admissible.add(value)
    assert sorted(admissible) == [37,43,61,89,127,131,139,149,157,193,239,283,311,337,353,367,
                                  439,457,461,467,503,523,557,569,571,577,587,607,631,647,653]
    print("Balanced switches, exact prime inverse through 674:", len(admissible), "of", len(primes))


GROUP = [(a, b) for a in (1, 2, 4) for b in range(7)]


def multiply(g, h):
    a, b = g
    c, d = h
    return a*c % 7, (a*d + b) % 7


def inverse(g):
    a, b = g
    c = pow(a, -1, 7)
    return c, -b*c % 7


def canonical(neighbors, conjugators):
    # All these changes of names, and taking the converse, preserve the count.
    reverse = {inverse(g) for g in neighbors}
    return min(tuple(sorted(renaming[g] for g in row))
               for renaming in conjugators for row in (neighbors, reverse))


class RootPathCounter:
    """Left translations reduce partial paths ending at any site to site zero."""

    def __init__(self):
        self.width = len(GROUP) - 1
        self.by_size = [[] for _ in range(self.width + 1)]
        for mask in range(1 << self.width):
            self.by_size[mask.bit_count()].append(mask)
        self.by_size = [np.array(level, dtype=np.uint32) for level in self.by_size]
        # For each predecessor, store exactly the possible target masks and
        # their translated smaller masks. The shared data serve every board.
        self.steps = {}
        bits = np.arange(1 << self.width, dtype=np.uint32)
        for i, v in enumerate(GROUP[1:]):
            renamed = np.zeros(bits.shape, dtype=np.uint32)
            for j, w in enumerate(GROUP[1:]):
                dest = GROUP.index(multiply(inverse(v), w))
                if dest:
                    renamed |= ((bits >> j) & 1) << (dest - 1)
            # Arrays use level-local target indices to keep DP addition simple.
            self.steps[v] = []
            for level in self.by_size:
                targets = np.flatnonzero(level & (1 << i)).astype(np.uint32)
                self.steps[v].append((targets, renamed[level[targets]]))

    def count(self, outgoing):
        incoming = [inverse(g) for g in outgoing]
        dp = np.zeros(1 << self.width, dtype=np.uint64)
        dp[0] = 1
        for size, level in enumerate(self.by_size[1:], 1):
            layer = np.zeros(level.size, dtype=np.uint64)
            for v in incoming:
                targets, sources = self.steps[v][size]
                layer[targets] += dp[sources]
            dp[level] = layer
        assert factorial(self.width) < 2**64
        return len(GROUP) * int(dp[-1])


def census():
    flag = lambda g: (g[1], frozenset((g[0]*i + g[1]) % 7 for i in (0, 1, 3)))
    p, line = flag(GROUP[0])
    cross = {g for g in GROUP if flag(g)[0] in line and p not in flag(g)[1]}
    assert len(set(map(flag, GROUP))) == 21 and len(cross) == 4
    inverse_pairs = [(g, inverse(g)) for g in GROUP if g < inverse(g)]
    assert len(inverse_pairs) == 10
    conjugators = [{g: multiply(multiply((a, b), g), inverse((a, b))) for g in GROUP}
                   for a in range(1, 7) for b in range(7)]
    all_shapes, filled_shapes = Counter(), Counter()
    for row in product(*inverse_pairs):
        key = canonical(row, conjugators)
        all_shapes[key] += 1
        if cross <= set(row):
            filled_shapes[key] += 1
    assert (sum(filled_shapes.values()), len(all_shapes), len(filled_shapes)) == (64, 16, 9)
    counter = RootPathCounter()
    heights = {key: counter.count(key) for key in all_shapes}
    partial = counter.count(cross)
    assert partial == 3934896 and partial % 168 == 0
    assert len(set(heights.values())) == 16 and gcd(*heights.values()) == 21
    print("Invariant partial-graph H:", partial)
    for tag, shapes in [('All maximally symmetric boards at one F21', all_shapes),
                        ('Completions of the cross incidence arrows', filled_shapes)]:
        spectrum = Counter()
        for key, mult in shapes.items():
            h = heights[key]
            assert h % 42 == 21
            spectrum[h] += mult
        expected_range = ((122621591397459, 123671298290967) if shapes is all_shapes
                          else (123345610052091, 123671298290967))
        assert (min(spectrum), max(spectrum)) == expected_range
        print(tag, "boards", sum(spectrum.values()), "different heights", len(spectrum),
              "range", (min(spectrum), max(spectrum)), "extremal multiplicities",
              (spectrum[min(spectrum)], spectrum[max(spectrum)]))
        print("  Minimum representative (a,b), outgoing from identity:",
              next(key for key in shapes if heights[key] == min(spectrum)))
        print("  Maximum representative (a,b), outgoing from identity:",
              next(key for key in shapes if heights[key] == max(spectrum)))
    print("Cross orbit, outgoing from identity:", sorted(cross))


if __name__ == '__main__':
    verify_plane()
    check_repairs()
    prime_inverse()
    census()
