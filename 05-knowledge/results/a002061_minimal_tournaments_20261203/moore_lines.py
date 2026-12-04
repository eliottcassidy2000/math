"""Exact local transverse-line family census for rooted Petersen and Hoffman–Singleton."""
from collections import Counter
from itertools import combinations, product
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moore_30240_two_center_function_20261203"))
from arith_check import hoffman_singleton


def independent_sets_avoiding_root(graph, size):
    """Increasing-label enumeration. Root 0 is absent."""
    neighbors = [sum(1 << i for i in adjacent) for adjacent in graph]

    def visit(eligible, partial):
        if len(partial) == size:
            yield frozenset(partial)
            return
        while len(partial) + eligible.bit_count() >= size:
            bit = eligible & -eligible
            eligible ^= bit
            v = bit.bit_length() - 1
            yield from visit(eligible & ~neighbors[v], partial + (v,))

    yield from visit((1 << len(graph)) - 2, ())


def valid_lines(rows, fibers):
    return (all(all(len(line & fiber) == 1 for fiber in fibers) for line in rows)
            and all(len(first & second) == 1 for first, second in combinations(rows, 2)))


def petersen_control():
    vertices = list(combinations(range(5), 2))
    graph = [{j for j, w in enumerate(vertices) if set(v).isdisjoint(w)} for v in vertices]
    fibers = [graph[h] - {0} for h in graph[0]]
    exterior = set.union(*fibers)
    lines = {frozenset((graph[v] & exterior) | {z}) for fiber in fibers for v in fiber for z in fiber}
    planes = [family for family in combinations(lines, 4) if valid_lines(family, fibers)]
    assert len(lines) == 8 and len(planes) == 2
    print("Petersen, fixed root: 8 local lines, exactly 2 Fano completions.")


def hoffman_singleton_control():
    graph = hoffman_singleton()
    fibers = {head: graph[head] - {0} for head in graph[0]}
    exterior = set.union(*fibers.values())
    classes = Counter()
    first_control = True
    for coclique in independent_sets_avoiding_root(graph, 15):
        singleton_heads = sorted(graph[0] & coclique)
        rich_heads = sorted(graph[0] - coclique)
        assert len(singleton_heads) == 3
        centers = [coclique & fibers[i] for i in rich_heads]
        assert all(len(row) == 3 for row in centers)
        admissible = total = 0
        possible_markers = set()
        for choices in product(*(fibers[i] for i in singleton_heads)):
            if any(w in graph[v] for v, w in combinations(choices, 2)):
                continue
            forbidden = set.union(*(graph[v] for v in choices))
            options = [row - forbidden for row in centers]
            possibilities = prod(map(len, options))
            if possibilities:
                admissible += 1
                total += possibilities
                possible_markers.update(product(*options))
                if first_control:
                    marks = [min(row) for row in options]
                    lines = [(graph[v] & exterior) | {z} for row,z in zip(centers,marks) for v in row]
                    lines.extend((graph[v] & exterior) | {v} for v in choices)
                    assert len(lines) == 15 and valid_lines(lines, fibers.values())
                    first_control = False
        assert len(possible_markers) == 3**4
        classes[admissible, total] += 1
    assert classes == {(108,948): 70}
    print("Hoffman–Singleton, fixed root: 70 cocliques, 948 local families each, 66,360 in all.")


def fano_state(pencil, transverse, odd):
    rows = [0]*7

    def triangle(i, j, k, reverse):
        if reverse:
            j, k = k, j
        rows[i] |= 1 << j
        rows[j] |= 1 << k
        rows[k] |= 1 << i

    for i in range(3):
        triangle(6, 2*i, 2*i+1, (pencil >> i) & 1)
    even = [t for t in product(range(2), repeat=3) if sum(t)%2 == 0]
    for i, (a, b, c) in enumerate(even):
        if odd:
            a, b, c = 1-a, 1-b, 1-c
        triangle(a, 2+b, 4+c, (transverse >> i) & 1)
    return tuple(rows)


def fano_tournaments():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chanpak_marked_product_switch_20261202"))
    from one_arc_check import path_counts

    cubes = [{(s,u):fano_state(s,u,odd) for s in range(8) for u in range(16)} for odd in (False, True)]
    boards = set(cubes[0].values()) | set(cubes[1].values())
    heights = {rows:path_counts(rows)[0][-1] for rows in boards}
    assert Counter(heights.values()) == {171:208, 189:32}
    shared = set(cubes[0].values()) & set(cubes[1].values())
    assert len(shared) == 16 and {heights[rows] for rows in shared} == {171}

    for (s,u), first in cubes[0].items():
        distances = {}
        for (ss,v), second in cubes[1].items():
            dist = sum((x^y).bit_count() for x,y in zip(first,second))//2
            predicted = 3*(s^ss).bit_count() + sum(((u>>i)^(v>>j)) & 1
                                                   for i in range(4) for j in range(4) if i!=j)
            assert dist == predicted
            distances[ss,v] = dist
        winners = [labels for labels,d in distances.items() if d == min(distances.values())]
        majority = sum(int((u & ~(1 << i)).bit_count() >= 2) << i for i in range(4))
        assert winners == [(s,majority)]
        if heights[first] == 189:
            assert distances[winners[0]] == 3 and heights[cubes[1][winners[0]]] == 171
            other = Counter(d for labels,d in distances.items() if heights[cubes[1][labels]] == 189)
            assert min(other) == 6 and other[6] == 2
    for low in shared:
        neighbors = [[high for high in cube.values() if heights[high] == 189
                      and sum((a^b).bit_count() for a,b in zip(low,high)) == 6] for cube in cubes]
        assert [len(group) for group in neighbors] == [1,1]
        left, right = (group[0] for group in neighbors)
        supports = [{i for i in range(7) if rows[i] != low[i]} for rows in (left,right)]
        assert all(len(sites) == 3 for sites in supports) and supports[0].isdisjoint(supports[1])
        both = tuple(a^b^c for a,b,c in zip(low,left,right))
        assert both not in boards and path_counts(both)[0][-1] == 171
    assert cubes[0][0,0] == (14,76,56,112,35,67,21)
    print("Two Fano cubes: 208 height 171, 32 height 189; all 16 shared states have disjoint triangle XOR switches.")


def central(n):
    return n*n-n+1


if __name__ == "__main__":
    assert [(m, central(m), central(central(m))) for m in (2,3,8)] == [
        (2,3,7), (3,7,43), (8,57,3193)]
    assert 56**2 - 8*(7**2+1) == 2736
    petersen_control()
    hoffman_singleton_control()
    fano_tournaments()
