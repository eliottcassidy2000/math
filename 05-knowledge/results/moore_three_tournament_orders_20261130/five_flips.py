"""Recover Hoffman–Singleton on the literal sites of five-flip product tournaments."""
from collections import Counter
from itertools import combinations
from random import Random


def check(condition, message):
    if not condition:
        raise ValueError(message)


def successor(out, cell, v):
    """The winner of the two outneighbors in a cyclic regular five-tournament."""
    first, second = out[v] & cell
    return first if second in out[first] else second


def cyclic_order(out, cell, origin):
    order = [origin]
    for _ in range(4):
        order.append(successor(out, cell, order[-1]))
    check(set(order) == cell and successor(out, cell, order[-1]) == origin, "invalid pentagon")
    return order


def paley_shores():
    residues = {1, 3, 4, 5, 9}
    out = {v: {w for w in range(1, 11) if (w-v) % 11 in residues} for v in range(1, 11)}
    shores = []
    for score in [5, 4]:
        cell = {v for v in out if len(out[v]) == score}
        shores.append(cyclic_order(out, cell, min(cell)))
    return out, shores


def build(pairs, offsets):
    base, (left, right) = paley_shores()
    addresses = left + right
    sites = range(50)
    out = {v: set() for v in sites}
    for v, w in combinations(sites, 2):
        i, x = divmod(v, 5)
        j, y = divmod(w, 5)
        forward = (y-x) % 5 in (1, 2) if i == j else addresses[j] in base[addresses[i]]
        if forward:
            out[v].add(w)
        else:
            out[w].add(v)
    for i, j in pairs:
        v, w = 5*i + offsets[i], 5*j + offsets[j]
        winner, loser = (v, w) if w in out[v] else (w, v)
        out[winner].remove(loser)
        out[loser].add(winner)
    return out


def recover_cells(out, shore):
    cells = set()
    for v in shore:
        cell = frozenset(w for w in shore
                         if len(((out[v] ^ out[w]) & shore) - {v, w}) <= 4)
        cells.add(cell)
    check(len(cells) == 5 and all(len(cell) == 5 for cell in cells)
          and set().union(*cells) == shore, "inner modules")
    return cells


def decode(out):
    """Use only directed adjacency on 50 arbitrarily named sites."""
    left = {v for v in out if len(out[v]) >= 26}
    right = {v for v in out if len(out[v]) <= 23}
    check(len(left) == len(right) == 25, "score shores")
    left_cells = recover_cells(out, left)
    right_cells = recover_cells(out, right)
    cells = left_cells | right_cells
    base = {a: set() for a in cells}
    origin = {}
    for a, b in combinations(cells, 2):
        pairs = [(v, w) for v in a for w in b]
        plus = [(v, w) for v, w in pairs if w in out[v]]
        minus = [(v, w) for v, w in pairs if v in out[w]]
        first, second = (a, b) if len(plus) > len(minus) else (b, a)
        base[first].add(second)
        rare = min((plus, minus), key=len)
        if rare:
            check(len(rare) == 1 and a not in origin and b not in origin, "paired tags")
            origin[a], origin[b] = rare[0]
    check(len(origin) == 10, "missing tags")
    partner = {}
    for a in left_cells:
        def initial_word(b):
            return tuple(v in base[a] for v in cyclic_order(base, right_cells, b))
        partner[a] = max(right_cells, key=initial_word)
    check(set(partner.values()) == right_cells, "canonical shore alignment")
    points = {a: cyclic_order(out, a, origin[a]) for a in left_cells | right_cells}
    graph = {v: set() for v in out}
    def edge(v, w):
        graph[v].add(w)
        graph[w].add(v)
    for cell, sites in points.items():
        step = 1 if cell in left_cells else 2
        for x in range(5):
            edge(sites[x], sites[(x+step) % 5])
    for a in left_cells:
        for s, b in enumerate(cyclic_order(base, right_cells, partner[a])):
            for x in range(5):
                edge(points[a][x], points[b][(x+s*s) % 5])
    return graph


def moore_test(graph):
    check(len(graph) == 50 and {len(ns) for ns in graph.values()} == {7}, "Moore degree")
    for v, w in combinations(graph, 2):
        check(len(graph[v] & graph[w]) == int(w not in graph[v]), "Moore common neighbors")


def rename(relation, bijection):
    return {bijection[u]: {bijection[v] for v in ns} for u, ns in relation.items()}


def swapped_product(pairs, anchors):
    base, (left, right) = paley_shores()
    addresses = left + right
    out = {v: set() for v in range(50)}
    for v, w in combinations(out, 2):
        i, x = divmod(v, 10)
        j, y = divmod(w, 10)
        forward = addresses[y] in base[addresses[x]] if i == j else (j-i) % 5 in (1, 2)
        winner, loser = (v, w) if forward else (w, v)
        out[winner].add(loser)
    for i, j in pairs:
        v, w = 10*i + anchors[i], 10*j + anchors[j]
        winner, loser = (v, w) if w in out[v] else (w, v)
        out[winner].remove(loser)
        out[loser].add(winner)
    return out


def swapped_decode(out):
    cells = {frozenset(w for w in out if len((out[v] ^ out[w]) - {v, w}) <= 11)
             for v in out}
    check(len(cells) == 5 and all(len(cell) == 10 for cell in cells)
          and set().union(*cells) == set(out), "outer ten-site modules")
    outer = {a: set() for a in cells}
    anchors = {a: set() for a in cells}
    for a, b in combinations(cells, 2):
        pairs = [(v, w) for v in a for w in b]
        plus = [(v, w) for v, w in pairs if w in out[v]]
        minus = [(v, w) for v, w in pairs if v in out[w]]
        first, second = (a, b) if len(plus) > len(minus) else (b, a)
        outer[first].add(second)
        for v, w in min((plus, minus), key=len):
            anchors[a].add(v)
            anchors[b].add(w)
    left_points, right_points = {}, {}
    for a in cells:
        left = {v for v in a if len(out[v] & a) == 5}
        right = a - left
        check(len(anchors[a]) == 1 and anchors[a] <= left, "high-shore anchor")
        origin = next(iter(anchors[a]))
        def word(b):
            return tuple(v in out[origin] for v in cyclic_order(out, right, b))
        right_origin = max(right, key=word)
        left_points[a] = cyclic_order(out, left, origin)
        right_points[a] = cyclic_order(out, right, right_origin)
    graph = {v: set() for v in out}
    def edge(v, w):
        graph[v].add(w)
        graph[w].add(v)
    for a in cells:
        for x in range(5):
            edge(left_points[a][x], left_points[a][(x+1) % 5])
            edge(right_points[a][x], right_points[a][(x+2) % 5])
        for s, b in enumerate(cyclic_order(outer, cells, a)):
            for x in range(5):
                edge(left_points[a][x], right_points[b][(x+s*s) % 5])
    return graph


def check_swapped(rng):
    patterns = 0
    for center in range(5):
        others = set(range(5)) - {center}
        for u, v in combinations(others, 2):
            w, z = sorted(others - {u, v})
            pairs = [(center, u), (center, v), (w, z)]
            board = swapped_product(pairs, [rng.randrange(5) for _ in range(5)])
            graph = swapped_decode(board)
            moore_test(graph)
            labels = list(range(50))
            rng.shuffle(labels)
            check(swapped_decode(rename(board, labels)) == rename(graph, labels), "swapped equivariance")
            patterns += 1
    print(f"Swapped factors: {patterns} three-flip patterns give (50,7,0,1).")


def perfect_matchings(sites):
    if not sites:
        yield ()
        return
    first, *others = sites
    for partner in others:
        rest = [v for v in others if v != partner]
        for pairs in perfect_matchings(rest):
            yield ((first, partner),) + pairs


def main():
    rng = Random(571005)
    counts, classes = Counter(), set()
    for pairs in perfect_matchings(list(range(10))):
        board = build(pairs, [rng.randrange(5) for _ in range(10)])
        graph = decode(board)
        moore_test(graph)
        # Multiplication by 4 advances the left cyclic order and retreats the right.
        orbit = set()
        for step in range(5):
            rotation = [(i+step) % 5 if i < 5 else 5+(i-step) % 5 for i in range(10)]
            moved = tuple(sorted(tuple(sorted((rotation[i], rotation[j]))) for i, j in pairs))
            orbit.add(moved)
        counts[len(orbit)] += 1
        classes.add(min(orbit))
        labels = list(range(50))
        rng.shuffle(labels)
        check(decode(rename(board, labels)) == rename(graph, labels), "label equivariance")
    check(counts == {1: 5, 5: 940} and len(classes) == 193, "pairing census")
    print("945 perfect matchings; each yields an equivariant 175-edge (50,7,0,1) graph.")
    print("193 host classes under relabeling: 5 with symmetry order five, 188 rigid.")
    pairs = [(i, 5+(-i) % 5) for i in range(5)]
    board = build(pairs, [0]*10)
    rotation = [5*((v//5+1) % 5) + v%5 if v < 25 else
                25 + 5*((v//5-1) % 5) + v%5 for v in range(50)]
    check(rename(board, rotation) == board, "rotation on tournament")
    check(rename(decode(board), rotation) == decode(board), "rotation on graph")
    print("The paired construction f(i)=-i preserves a common order-five rotation.")
    check_swapped(rng)


if __name__ == "__main__":
    main()
