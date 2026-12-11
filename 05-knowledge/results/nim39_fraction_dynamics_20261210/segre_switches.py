"""The six complementary pentagon pairs and the full marked Segre cube."""
from collections import Counter, deque
from itertools import combinations

POINTS = range(5)
EDGES = list(combinations(POINTS, 2))
FULL = (1 << len(EDGES))-1


def degrees(mask):
    return tuple(sum((mask >> j) & 1 for j, e in enumerate(EDGES) if i in e)
                 for i in POINTS)


def cut(vertices):
    return sum(1 << j for j, (a, b) in enumerate(EDGES)
               if ((vertices >> a) ^ (vertices >> b)) & 1)


def parity_boundary(mask):
    return sum((d & 1) << i for i, d in enumerate(degrees(mask)))


def threshold(mask):
    remaining = set(POINTS)
    while remaining:
        for i in remaining:
            degree = sum((mask >> j) & 1 for j, edge in enumerate(EDGES)
                         if i in edge and remaining.issuperset(edge))
            if degree in (0, len(remaining)-1):
                break
        else:
            return False
        remaining.remove(i)
    return True


def act(mask, cycle):
    perm = dict(zip(cycle, cycle[1:] + cycle[:1]))
    result = 0
    for j, (a, b) in enumerate(EDGES):
        if mask & (1 << j):
            edge = tuple(sorted((perm.get(a, a), perm.get(b, b))))
            result |= 1 << EDGES.index(edge)
    return result


def main():
    pentagons = {m for m in range(FULL+1) if degrees(m) == (2,)*5}
    axes = sorted({min(m, m ^ FULL) for m in pentagons})
    def axis_image(m, cycle):
        moved = act(m, cycle)
        return min(moved, moved ^ FULL)

    rectangles = {}
    matchings = {}
    for edge in EDGES:
        triple = tuple(i for i in POINTS if i not in edge)
        one_side = {axes[0], axis_image(axes[0], triple),
                    axis_image(axes[0], triple[::-1])}
        assert len(one_side) == 3
        rectangles[edge] = one_side
        matchings[edge] = {(a, axis_image(a, edge)) for a in axes}
    assert len({frozenset(s) for s in rectangles.values()}) == 10
    for e in EDGES:
        for f in EDGES:
            side = rectangles[f]
            crosses = all((a in side) != (b in side) for a, b in matchings[e])
            assert crosses == (e == f or set(e).isdisjoint(f))

    distance = {m: 0 for m in range(FULL+1) if threshold(m)}
    queue = deque(distance)
    while queue:
        m = queue.popleft()
        for j in range(10):
            v = m ^ (1 << j)
            if v not in distance:
                distance[v] = distance[m]+1
                queue.append(v)
    cuts = {cut(s) for s in range(1 << 5)}
    rows = {}
    excluded = set()
    for m in range(FULL+1):
        boundary = parity_boundary(m)
        orbit = [m ^ c for c in cuts]
        assert len({parity_boundary(g) for g in orbit}) == 16
        losing = m ^ cut(boundary)
        assert parity_boundary(losing) == 0
        if min(distance[g] for g in orbit) > 0:
            excluded.add(losing)
            assert sorted(distance[g] for g in orbit) == [1]*15 + [3]
        rows.setdefault((boundary, m.bit_count()%2), Counter())[distance[m]] += 1
    target = {0: [(2,30,0,0),(20,0,0,12)], 2: [(18,2,12,0),(8,24,0,0)],
              4: [(2,30,0,0),(8,24,0,0)]}
    for (v, p), counts in rows.items():
        assert tuple(counts[d] for d in range(4)) == target[v.bit_count()][p]
    assert len(axes) == 6 and len(excluded) == 12 and excluded == pentagons
    for m in excluded:
        for v in excluded:
            cost = min((m ^ v ^ c).bit_count() for c in cuts)
            assert cost == (0 if m == v else 4 if m ^ v == FULL else 2)
    print('100 containment entries; 32 syndrome/parity fibers; 12 excluded pentagons')
    print('for each fixed odd-vertex subset, distances 0..3 by parity:', target)


if __name__ == '__main__':
    main()
