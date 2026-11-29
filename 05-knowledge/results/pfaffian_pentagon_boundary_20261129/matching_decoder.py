"""Distance, ambiguities, five-arc sensors, and adaptive decisions at order six."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

PREVIOUS = Path(__file__).resolve().parent.parent / 'tournament_11_plus_4_petersen_pfaffian_20261129'
sys.path.insert(0, str(PREVIOUS))
from replay import paths

EDGES = tuple(combinations(range(6), 2))
FULL = (1 << 15) - 1


def mask(edges):
    return sum(1 << EDGES.index(tuple(sorted(e))) for e in edges)


MATCHINGS = tuple(mask(es) for es in combinations(EDGES, 3)
                  if len({u for edge in es for u in edge}) == 6)
KERNEL = sorted({sum(((((s >> i) ^ (s >> j) ^ s.bit_count()) & 1) << e)
                     for e, (i, j) in enumerate(EDGES)) for s in range(64)})


def syndrome(x):
    return sum(((x & m).bit_count() % 2) << j for j, m in enumerate(MATCHINGS))


def components(x):
    groups = [{v} for v in range(6)]
    for e, (i, j) in enumerate(EDGES):
        if x & (1 << e):
            a, b = next(a for a in groups if i in a), next(b for b in groups if j in b)
            if a != b:
                groups.remove(b)
                a.update(b)
    return groups


def pentagon(x):
    degrees = [sum(bool(x & (1 << e)) for e, pair in enumerate(EDGES) if u in pair)
               for u in range(6)]
    return sorted(degrees) == [0, 2, 2, 2, 2, 2]


def census():
    assert len(KERNEL) == 32 and all(syndrome(x) == 0 for x in KERNEL)
    seen, far = set(), []
    distances = defaultdict(Counter)
    for x in range(1 << 15):
        if x in seen:
            continue
        coset = [x ^ k for k in KERNEL]
        seen.update(coset)
        d = min(y.bit_count() for y in coset)
        distances[d][sum(y.bit_count() == d for y in coset)] += 1
        if d == 6:
            unchanged = [m for m in MATCHINGS if (x & m).bit_count() % 2 == 0]
            assert len(unchanged) == 5 and sum(unchanged) == FULL
            assert all(not (u & v) for u, v in combinations(unchanged, 2))
            assert sum(pentagon(FULL ^ y) for y in coset) == 12
            far.append(tuple(unchanged))
    assert len(set(far)) == 6
    assert [sum(row.values()) for _, row in sorted(distances.items())] == [1, 15, 105, 355, 400, 142, 6]
    print('Distance to nearest representative, multiplicities:', dict(distances))

    sensors = Counter()
    for es in combinations(EDGES, 5):
        group = mask(es)
        if all((group & x) != 0 for x in KERNEL if x):
            sizes = tuple(sorted(map(len, components(group))))
            sensors[sizes, pentagon(group)] += 1
    print('Minimum fixed sensors by component sizes and pentagon flag:', sensors)


def query_depth(values, tests):
    color = {}
    for i, value in enumerate(values):
        color[value] = color.get(value, 0) | (1 << i)
    @cache
    def depth(pool):
        if any(pool & ~same == 0 for same in color.values()):
            return 0
        return 1 + min(max(depth(pool & yes), depth(pool & ~yes)) for yes in tests
                       if pool & yes and pool & ~yes)
    return depth((1 << len(values)) - 1)


def adaptive():
    # The six representatives cover all rooted switching states up to cuts,
    # relabeling and converse (which permute/complement query columns).
    for rep in (0, 64, 128, 320, 1280, 1312):
        masks = [rep ^ k for k in KERNEL]
        heights = [paths(m) for m in masks]
        raw = [sum(1 << i for i, m in enumerate(masks) if m & (1 << e)) for e in range(15)]
        parities = {0}
        for yes in raw:
            parities.update({x ^ yes for x in parities})
        # A question and its complement give the same split.
        domain = (1 << len(masks)) - 1
        parities = {x if x & 1 == 0 else x ^ domain for x in parities}
        assert len(parities) == 32
        assert query_depth(heights, raw) == query_depth(heights, parities) == 4
        periods = {y for y in KERNEL if all(paths(m ^ y) == h for m, h in zip(masks, heights))}
        working_sets = sum(all(y in periods or (mask(es) & y) for y in KERNEL)
                           for es in combinations(EDGES, 4))
        expected = {0: 0, 64: 0, 128: 0, 320: 5, 1280: 81, 1312: 81}
        assert working_sets == expected[rep]
        gains = Counter()
        for e in range(15):
            change = [paths(m ^ (1 << e)) - h for m, h in zip(masks, heights)]
            gains[query_depth(change, raw), query_depth(change, parities)] += 1
        print('Representative, count depth, signed-gain depths:', rep, 4, dict(gains))


if __name__ == '__main__':
    census()
    adaptive()
