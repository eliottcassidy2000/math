"""Build the split design and enumerate all its labelled Petersen sextets."""

from collections import Counter, deque
from itertools import combinations
from functools import cache, reduce
from operator import xor


LETTERS = frozenset(range(6))
SITES = [frozenset(triple) for triple in combinations(range(6), 3) if 0 in triple]
EDGES = list(combinations(range(10), 2))


def crossing_pairs(side):
    return {frozenset((a, b)) for a in side for b in LETTERS - side}


def make_sextet():
    boards = [0] * 6
    for edge, (i, j) in enumerate(EDGES):
        left, right = SITES[i], SITES[j]
        cells = (left & right, left - right, right - left, LETTERS - (left | right))
        color = set.union(*(set(cell) for cell in cells if len(cell) == 1))
        assert len(color) == 2
        assert frozenset(color) in crossing_pairs(left) & crossing_pairs(right)
        for x in LETTERS:
            a = left if x in left else LETTERS - left
            b = right if x in right else LETTERS - right
            assert (a & b == {x}) == (x in color)
        for x in color:
            boards[x] |= 1 << edge
    for a, b in combinations(boards, 2):
        common = [edge for i, edge in enumerate(EDGES) if (a & b) >> i & 1]
        assert len(common) == 3 and len(set().union(*map(set, common))) == 6
    for x, y in combinations(range(6), 2):
        together = {i for i, side in enumerate(SITES) if (x in side) == (y in side)}
        cut = sum(1 << k for k, (u, v) in enumerate(EDGES) if (u in together) != (v in together))
        assert len(together) == 4 and boards[x] ^ boards[y] == cut
    return boards


def check_code(boards):
    words = {}
    for size in range(7):
        for labels in combinations(range(6), size):
            word = reduce(xor, (boards[x] for x in labels), 0)
            words[word] = size % 2
            incident = [0] * 10
            for i, (u, v) in enumerate(EDGES):
                if word >> i & 1:
                    incident[u] += 1
                    incident[v] += 1
            assert all(d % 2 == size % 2 for d in incident)
            if size == 3:
                side = frozenset(labels)
                site = SITES.index(side if 0 in side else LETTERS - side)
                swaps = {}
                for a in side:
                    for b in LETTERS - side:
                        new_side = (side - {a}) | {b}
                        pos = SITES.index(new_side if 0 in new_side else LETTERS - new_side)
                        swaps[pos] = (a, b)
                assert len(swaps) == 9 and incident[site] == 9
                for i, (u, v) in enumerate(EDGES):
                    if site in (u, v):
                        continue
                    (a, b), (c, d) = swaps[u], swaps[v]
                    assert bool(word >> i & 1) == (a != c and b != d)
    weights = Counter(word.bit_count() for word in words)
    assert weights == {0: 1, 15: 6, 24: 15, 27: 10}
    even = [word for word, parity in words.items() if parity == 0]
    odd = [word for word, parity in words.items() if parity == 1]
    assert len(even) == len(odd) == 16
    rows = [{j for j in odd if i ^ j in boards} for i in even]
    assert all(len(row) == 6 for row in rows)
    assert all(len(a & b) == 2 for a, b in combinations(rows, 2))
    print(f"Code weights {dict(sorted(weights.items()))}; ten cones and 2-(16,6,2) verified.")


def common_paths(boards):
    out = [set() for _ in SITES]
    for bit, (i, j) in enumerate(EDGES):
        directions = {board >> bit & 1 for board in boards}
        if directions == {0}:
            out[i].add(j)
        if directions == {1}:
            out[j].add(i)

    @cache
    def count(v, used):
        if used == (1 << len(SITES)) - 1:
            return 1
        return sum(count(w, used | (1 << w)) for w in out[v] if not used >> w & 1)

    return out, sum(count(v, 1 << v) for v in range(len(SITES)))


def check_tournament_paths(boards):
    for indices in combinations(range(6), 3):
        side = frozenset(indices)
        out, total = common_paths([boards[x] for x in indices])
        assert total == 0
        undirected = [neighbors | {j for j in range(10) if i in out[j]}
                      for i, neighbors in enumerate(out)]
        base = SITES.index(side if 0 in side else LETTERS - side)
        assert not undirected[base]
        for a in side:
            triangle = set()
            for b in LETTERS - side:
                swap = (side - {a}) | {b}
                triangle.add(SITES.index(swap if 0 in swap else LETTERS - swap))
            assert all(undirected[v] == triangle - {v} for v in triangle)
    counts = [common_paths([board])[1] for board in boards]
    overlaps = sum(common_paths(pair)[1] for pair in combinations(boards, 2))
    assert counts == [11491, 11635, 8205, 7411, 5593, 1597] and overlaps == 0
    print(f"One ordered sextet: heights {counts}, summed pair overlap {overlaps}, "
          f"distinct paths {sum(counts) - overlaps}.")


def relabelling_moves():
    # An adjacent vertex swap interchanges eight pairs of edge bits. Group
    # equal bit-displacements so one bitmask operation moves several at once.
    moves = []
    for j in range(9):
        shifts = {}
        for k in range(10):
            if k in (j, j + 1):
                continue
            a = EDGES.index(tuple(sorted((j, k))))
            b = EDGES.index(tuple(sorted((j + 1, k))))
            shifts[b - a] = shifts.get(b - a, 0) | (1 << a)
        moves.append(list(shifts.items()))
    return moves


def act(board, shifts):
    result = board
    for distance, mask in shifts:
        change = (board ^ (board >> distance)) & mask
        result ^= change | (change << distance)
    return result


def check_orbit(boards):
    sextet = tuple(sorted(boards))
    moves = relabelling_moves()
    pending = deque([sextet])
    seen = {sextet}
    members = set()
    while pending:
        current = pending.popleft()
        assert members.isdisjoint(current)
        members.update(current)
        for move in moves:
            neighbor = tuple(sorted(act(word, move) for word in current))
            if neighbor not in seen:
                seen.add(neighbor)
                pending.append(neighbor)
    assert len(seen) == 5040 and len(members) == 30240
    print(f"Labelled orbit: {len(seen)} disjoint sextets containing {len(members)} boards.")


if __name__ == "__main__":
    sextet = make_sextet()
    check_code(sextet)
    check_tournament_paths(sextet)
    check_orbit(sextet)
