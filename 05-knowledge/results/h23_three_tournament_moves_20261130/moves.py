"""Verify the pentagon change, the H=121 fair choices, and the three-move distance."""
from collections import Counter, deque
from itertools import combinations, permutations
from pathlib import Path

from neighbors import add, beats, bit, height, require


def rows_from_code(n, code):
    return tuple(sum(1 << v for v in range(n) if v != u and beats(code, u, v))
                 for u in range(n))


def words(rows):
    def visit(last, remaining, path):
        if not remaining:
            yield path
            return
        available = rows[last] & remaining
        while available:
            step = available & -available
            available -= step
            v = step.bit_length() - 1
            yield from visit(v, remaining ^ step, path + (v,))

    full = (1 << len(rows)) - 1
    return {path for v in range(len(rows)) for path in visit(v, full ^ (1 << v), (v,))}


def reverse(rows, i, j):
    changed = list(rows)
    changed[i] ^= 1 << j
    changed[j] ^= 1 << i
    return tuple(changed)


def cycle_inventory(rows):
    groups = []
    for length in (3, 5, 7):
        cycles = []
        for vertices in combinations(range(len(rows)), length):
            for tail in permutations(vertices[1:]):
                cycle = (vertices[0],) + tail
                if all(rows[u] & (1 << v) for u, v in zip(cycle, cycle[1:] + cycle[:1])):
                    cycles.append(cycle)
        groups.append(cycles)
    pairs = sum(set(c).isdisjoint(d) for c, d in combinations(groups[0], 2))
    return tuple(len(g) for g in groups) + (pairs,)


def marked_pentagons():
    seed = 1088
    old = rows_from_code(7, add(6, seed, 30))
    new = reverse(old, 2, 6)
    other = reverse(rows_from_code(7, add(6, seed, 0)), 1, 6)
    require(len(words(other)) == 109 and
            all(len(words(reverse(other, i, j))) != 105 for i, j in combinations(range(7), 2)),
            'second 109 has no downward flip to 105')
    for graph, expected in ((old, (11, 21, 8, 6)), (new, (11, 23, 8, 6))):
        profile = cycle_inventory(graph)
        require(profile == expected, 'odd simple cycles and disjoint triangle pairs')
        require(len(words(graph)) == 1 + 2 * sum(profile[:3]) + 4 * profile[3],
                'independent path count and odd-cycle expansion')
    print('One flip changes the pentagon count from 21 to 23 and H from 105 to 109.')


def fair_census():
    filename = Path(__file__).with_name('strong121.txt')
    census = Counter()
    end_max = Counter()
    for line in filename.read_text().splitlines():
        rows = tuple(map(int, line.split()))
        n = len(rows)
        before = words(rows)
        require(len(before) == 121, 'strong core height')
        endpoints = [sum(path[position] == v for path in before)
                     for v in range(n) for position in (0, -1)]
        end_max[n] = max(end_max[n], *endpoints)
        values = {len(words(reverse(rows, i, j))) for i, j in combinations(range(n), 2)}
        census[n, 0] += 1
        census[n, 127] += 127 in values
        census[n, 131] += 131 in values
        require(not {127, 131} <= values, 'incompatible fair choices at 121')
    require([[census[n, j] for j in (0, 127, 131)] for n in (7, 8, 9)] ==
            [[4, 0, 2], [4, 0, 2], [4, 2, 0]], 'fair choice table')
    require(dict(end_max) == {7: 33, 8: 46, 9: 50}, 'largest endpoint counts')

    seven = rows_from_code(7, add(6, 1088, 19))
    nine = (314, 508, 505, 496, 480, 448, 385, 1, 128)
    for rows, arcs, expected in (
        (seven, ((1, 6), (2, 6)), ((69, 64, 5), (131, 100, 31))),
        (nine, ((0, 3), (0, 5)), ((103, 100, 3), (127, 116, 11))),
    ):
        old = words(rows)
        for (i, j), counts in zip(arcs, expected):
            new = words(reverse(rows, i, j))
            require((len(new), len(old & new), len(new - old)) == counts, 'literal path sets')
    print('Twelve H=121 core flip decks and both labelled pairs of readings verified.')


def geometry_on_three_labels():
    """Compare the distance formula to BFS with all three operations and all rosters."""
    labels = frozenset(range(3))
    subsets = [frozenset(s) for k in range(4) for s in combinations(sorted(labels), k)]

    def pairs(roster):
        return sum(1 << bit(i, j) for i, j in combinations(sorted(roster), 2))

    states = [(s, c) for s in subsets for c in range(8) if c & ~pairs(s) == 0]
    for start in states:
        distance = {start: 0}
        frontier = deque([start])
        while frontier:
            s, c = node = frontier.popleft()
            for t, d in states:
                if (t, d) in distance:
                    continue
                if t == s:
                    adjacent = (c ^ d).bit_count() == 1
                else:
                    adjacent = len(t ^ s) == 1 and (c ^ d) & pairs(s & t) == 0
                if adjacent:
                    distance[t, d] = distance[node] + 1
                    frontier.append((t, d))
        s, c = start
        for t, d in states:
            expected = min(len(s - keep) + len(t - keep) + ((c ^ d) & pairs(keep)).bit_count()
                           for keep in subsets if keep <= s & t)
            require(distance[t, d] == expected, 'exact editable-roster distance')
    # Two expansions of the same board differ at three incident arcs.
    z, y = 30, 19
    require((z ^ y).bit_count() == 3 and
            (height(7, add(6, 1088, z)), height(7, add(6, 1088, y))) == (105, 121),
            'distance-two via deletion and reattachment')
    print('All 18 labelled states on subsets of three labels pass the distance test.')


def one_add_encoding():
    def cut_height(wins):
        return 1 + 2 * sum(1 if j-i == 1 else 1 << (j-i-2)
                           for i in range(len(wins)) if wins[i]
                           for j in range(i+1, len(wins)) if not wins[j])

    for m in range(1, 9):
        scale = 2 * ((1 << (m+1)) - 1)
        for value in range(1 << m):
            prefix = [(value >> j) & 1 for j in reversed(range(m))]
            full = prefix + [0] * (m+2)
            count = cut_height(full)
            require(count == cut_height(prefix + [0]) + scale * value, 'tail law')
            require((count-1) // scale == value, 'recover all input comparisons')
            if m <= 3:
                q = add(len(full), 0, sum(b << i for i, b in enumerate(full)))
                require(height(len(full)+1, q) == count, 'literal transitive-base extension')
    first = add(6, 1088, 45)
    require((height(7, first), height(8, add(7, first, 125))) == (75, 127),
            '23 to 127 in two additions')
    print('One-add integer decoder through eight bits and the two-add route to 127 verified.')


if __name__ == '__main__':
    marked_pentagons()
    fair_census()
    geometry_on_three_labels()
    one_add_encoding()
