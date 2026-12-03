"""Exact star-view controls on the fixed forward Hamilton path, with one-bit masks forward."""
from collections import Counter
from functools import lru_cache
import gzip
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]


def free_edges(n):
    return [(i, j) for i, j in combinations(range(n), 2) if i + 1 < j]


def mirror(n, e):
    i, j = e
    return n - 1 - j, n - 1 - i


def least_unseen(n, s):
    if s < 2:
        return 0
    a = s // 2
    if s % 2 == 0:
        return (a - 1) ** 2
    return a * (a - n % 2)


def coverage_check():
    for n in range(3, 15):
        pairs = [(e, mirror(n, e)) for e in free_edges(n) if e < mirror(n, e)]
        for s in range(n + 1):
            def unseen(w):
                return sum((i in w and j in w) or (a in w and b in w)
                           for (i, j), (a, b) in pairs)
            assert min(unseen(set(w)) for w in combinations(range(n), s)) == least_unseen(n, s)
    # Verify the claimed posterior by enumerating the joint observation and blue flag.
    for n in range(3, 7):
        tiles = free_edges(n)
        pairs = [(i, tiles.index(mirror(n, e))) for i, e in enumerate(tiles) if e < mirror(n, e)]
        for group in range(1 << n):
            seen = sum(1 << i for i, (a, b) in enumerate(tiles) if group & ((1 << a) | (1 << b)))
            complete = sum(bool(seen >> i & 1 and seen >> j & 1) for i, j in pairs)
            blue, total = Counter(), Counter()
            for x in range(1 << len(tiles)):
                view = seen & x
                total[view] += 1
                if all((x >> i ^ x >> j) & 1 == 0 for i, j in pairs):
                    blue[view] += 1
            for view, count in total.items():
                consistent = all(not (seen >> i & seen >> j & (view >> i ^ view >> j) & 1)
                                 for i, j in pairs)
                assert blue[view] * (1 << (len(pairs) - complete)) == count * consistent
    print("All coalition sizes and all site sets through n=14; full conditional blue counts through n=6.")


def menu_check():
    prefix = ROOT / '05-knowledge/results/metagraph_order8_20261023'
    with gzip.open(prefix / 'owner_map.u16.gz', 'rb') as stream:
        owners8 = np.frombuffer(stream.read(), dtype='<u2')
    assert len(owners8) == 1 << 21
    edges8 = free_edges(8)
    expected = {3:(2, 1, 1), 4:(3, 1, 1), 5:(10, 2, 1), 6:(34, 2, 1),
                7:(272, 5, 5), 8:(3528, 4, 2)}
    for n in range(3, 9):
        edges = free_edges(n)
        masks = np.arange(1 << len(edges), dtype=np.int32)
        whole = np.full_like(masks, (1 << 21) - 1)
        reflected = np.zeros_like(masks)
        for k, (i, j) in enumerate(edges):
            bit = (masks >> k) & 1
            whole ^= (bit ^ 1) << edges8.index((i + 8 - n, j + 8 - n))
            reflected |= bit << edges.index(mirror(n, (i, j)))
        # Padding by ordered sources distinguishes ordinary owners. Merge using
        # the reflection on the small board, before doing the padding.
        ordinary = owners8[whole]
        _, node = np.unique(np.minimum(ordinary, ordinary[reflected]), return_inverse=True)
        masses = np.bincount(node)
        freq_codes = {}
        for i, edge in enumerate(edges):
            if edge > mirror(n, edge):
                continue
            count = np.bincount(node[(masks >> i) & 1 != 0], minlength=len(masses))
            divisor = np.gcd(count, masses)
            _, codes = np.unique(np.column_stack((count // divisor, masses // divisor)),
                                 axis=0, return_inverse=True)
            freq_codes[edge] = codes.tolist()
        max_profiles = []
        for d in range(1, len(freq_codes) + 1):
            sizes = {menu: len(set(zip(*(freq_codes[e] for e in menu))))
                     for menu in combinations(freq_codes, d)}
            winners = [menu for menu, size in sizes.items() if size == len(masses)]
            max_profiles.append(max(sizes.values()))
            if winners:
                break
        assert (len(masses), d, len(winners)) == expected[n]
        if n == 8:
            assert max_profiles == [2992, 3503, 3524, 3528]
            assert set(winners) == {((0, 2), (0, z), (1, 3), (2, 4)) for z in (4, 5)}
            stars = []
            for vertex in range(n):
                slots = [i for i, e in enumerate(edges) if vertex in e]
                pattern = np.zeros_like(masks)
                for j, i in enumerate(slots):
                    pattern |= ((masks >> i) & 1) << j
                size = 1 << len(slots)
                raw = np.bincount(size * node + pattern, minlength=size * len(masses))
                matrix = raw.reshape((len(masses), size))
                reduced = matrix // np.gcd.reduce(matrix, axis=1)[:, None]
                stars.append([r.tobytes() for r in reduced])
            assert [len(set(star)) for star in stars] == [3491,3514,3524,3516,3516,3524,3514,3491]
            assert sum(len(set(zip(stars[i], stars[j]))) == 3528
                       for i, j in combinations(range(n), 2)) == 12
        print(f"n={n}: {len(masses)} nodes, {d} normalized tile frequencies, {len(winners)} minimum menus")


def forward_rows(n, backwards):
    rows = [0] * n
    for i, j in combinations(range(n), 2):
        if (i, j) in backwards:
            i, j = j, i
        rows[i] |= 1 << j
    return rows


def hamilton(rows):
    n = len(rows)

    @lru_cache(None)
    def extend(i, unused):
        if not unused:
            return 1
        allowed = rows[i] & unused
        count = 0
        while allowed:
            bit = allowed & -allowed
            allowed ^= bit
            count += extend(bit.bit_length() - 1, unused ^ bit)
        return count
    return sum(extend(i, ((1 << n) - 1) ^ (1 << i)) for i in range(n))


def ambiguity_family(t):
    n = 6*t - 2
    edges = free_edges(n)
    stars = [sum(1 << k for k, e in enumerate(edges) if v in e) for v in range(n)]
    first = None
    partners = []
    for rest in product((0, 1), repeat=t-1):
        phase = (0,) + rest
        starts = [n - 3 - 3*i if side else 3*i for i, side in enumerate(phase[:-1])]
        starts.append(3*(t-1) + phase[-1])
        backward = {(i, i+2) for i in starts}
        mirror_back = {mirror(n,e) for e in backward}
        pair = [sum(1 << edges.index(e) for e in b) for b in (backward, mirror_back)]
        laws = [tuple(sorted(x & star for x in pair)) for star in stars]
        if first is None:
            first = laws
        assert laws == first
        assert hamilton(forward_rows(n, backward)) == 3**t
        partners.append(hamilton(forward_rows(n, set(edges) - backward)))
    return partners


def lower_bound_seeds():
    n = 7
    edges = free_edges(n)
    short = [k for k, (i, j) in enumerate(edges) if j - i == 2]
    seen = []
    for code in (1283, 2681):
        rows = forward_rows(n, {e for k, e in enumerate(edges) if not (code >> k) & 1})
        words = [p for p in permutations(range(n)) if all(rows[i] >> j & 1 for i, j in zip(p, p[1:]))]
        masks = {sum(((rows[p[i]] >> p[j]) & 1) << k for k, (i,j) in enumerate(edges)) for p in words}
        assert len(words) == 135 and len(masks) == 45
        assert any(rows[p[-1]] >> p[0] & 1 for p in words)
        assert sorted(r.bit_count() for r in rows) in ([2,2,2,3,4,4,4],[2,2,3,3,3,4,4])
        assert [sum((x >> k) & 1 for x in masks) for k in short] == [20,23,22,23,20]
        seen.append(tuple(sorted(r.bit_count() for r in rows)))
    assert seen[0] != seen[1]
    assert ambiguity_family(2) == [245,217]
    assert ambiguity_family(3) == [12275,11907,10939,11363]
    print("Seven-site matching short-chord seed and all 10/16-site ambiguity-family partner heights pass.")


if __name__ == '__main__':
    coverage_check()
    menu_check()
    lower_bound_seeds()
