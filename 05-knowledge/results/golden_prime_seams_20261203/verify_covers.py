"""Replay the five-address covers, Latin obstruction and square-residue test."""

from collections import Counter, deque
from itertools import combinations, permutations, product
from pathlib import Path
import sys

TOWER = Path(__file__).resolve().parent.parent / "petersen_golden_seams_20261203"
sys.path.insert(0, str(TOWER))
from tower_check import lift, pentagons


def require(ok, message):
    if not ok:
        raise ValueError(message)


def connect(graph, left, right):
    graph[left].add(right)
    graph[right].add(left)


def distances(graph, start):
    result = {start: 0}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        for v in graph[u] - result.keys():
            result[v] = result[u] + 1
            queue.append(v)
    return result


def orbit_type(action):
    unseen = set(range(5))
    lengths = []
    while unseen:
        z = min(unseen)
        size = 0
        while z in unseen:
            unseen.remove(z)
            size += 1
            z = action[z]
        lengths.append(size)
    return tuple(sorted(lengths))


def check_torus():
    cells = list(product(range(5), repeat=2))
    quotient = {cell: set() for cell in cells}
    graph = {(*cell, z): set() for cell in cells for z in range(5)}
    transport = {}
    for i, j in cells:
        for z in range(5):
            connect(graph, (i, j, z), (i, j, (z + 1) % 5))
        for target, b in [(((i + 1) % 5, j), 0), ((i, (j + 1) % 5), 1)]:
            connect(quotient, (i, j), target)
            for z in range(5):
                image = (2 * z + b) % 5
                connect(graph, (i, j, z), (*target, image))
                transport[(i, j), target, z] = image
                transport[target, (i, j), image] = z

    def walk(cycle):
        action = []
        for start in range(5):
            z = start
            for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                z = transport[a, b, z]
            action.append(z)
        return action

    def audit_cycles(length, kind):
        # Fix the least vertex and the order of its two neighbors.
        count = 0
        for root in cells:
            def dfs(path):
                if len(path) == length:
                    if path[-1] in quotient[root] and path[1] < path[-1]:
                        require(orbit_type(walk(path)) == kind, f"cycle {path}")
                        return 1
                    return 0
                return sum(dfs(path + [v]) for v in quotient[path[-1]]
                           if v > root and v not in path)
            count += dfs([root])
        return count

    square_count = audit_cycles(4, (5,))
    pentagon_count = audit_cycles(5, (1, 4))
    require((square_count, pentagon_count) == (25, 10), "quotient census")
    for width in range(1, 5):
        rectangle = ([(i, 0) for i in range(width+1)] +
                     [(i, 1) for i in reversed(range(width+1))])
        expected = (1, 1, 1, 1, 1) if (2**width-1) % 5 == 0 else (5,)
        require(orbit_type(walk(rectangle)) == expected, "strip holonomy")
    staircase = [cell for i in range(5) for cell in ((i, i), ((i+1) % 5, i))]
    require(orbit_type(walk(staircase)) == (1, 2, 2), "diagonal staircase")
    east = walk([(i, 0) for i in range(5)])
    north = walk([(0, j) for j in range(5)])
    group = {tuple(range(5))}
    current = Counter({tuple(range(5)): 1})
    for length in range(1, 17):
        child = Counter()
        for g, count in current.items():
            for macro in (east, north):
                child[tuple(macro[g[z]] for z in range(5))] += count
        group.update(child)
        current = child
        actual = sum(count * (sum(g[z] == z for z in range(5))-1)
                     for g, count in current.items())
        require(actual == (4 if length % 4 == 0 else 0), "macro trace")
        if length % 4 == 0:
            for g, count in current.items():
                require(count == (2**length-1)//5 + (g[0] == 0),
                        "macro color multiplicities")
    require(len(group) == 20, "full affine holonomy")
    seam_count = 0
    for a in quotient:
        for b in quotient[a]:
            if a >= b:
                continue
            seam = {u: {v for v in graph[u] if v[:2] in (a, b)}
                    for u in graph if u[:2] in (a, b)}
            require(len(seam) == 10 and all(len(v) == 3 for v in seam.values()),
                    "seam order and degree")
            require(all(max(distances(seam, u).values()) == 2
                        and len(distances(seam, u)) == 10 for u in seam),
                    "seam Moore equality")
            seam_count += 1
    require(seam_count == 50, "number of Petersen seams")
    diam = 0
    for u in graph:
        dist = distances(graph, u)
        require(len(dist) == 125 and len(graph[u]) == 6, "torus degree/connectivity")
        require(sum(d <= 2 for d in dist.values()) == 37, "girth at least five")
        diam = max(diam, max(dist.values()))
    vertices = sorted(graph)
    index = {v: i for i, v in enumerate(vertices)}
    base = [{index[w] for w in graph[v]} for v in vertices]
    parent_counts = pentagons(base)
    require(parent_counts == [32, 31, 31, 31, 32] * 25, "rooted integer defect")
    child, group_order = lift(base)
    child_counts = pentagons(child)
    require(len(child) == 625 and len(child[0]) == 8 and group_order == 20, "second lift")
    require(all(sum(child_counts[5*i:5*i+5]) == 155+count
                for i, count in enumerate(parent_counts)), "625-site pentagon conservation")
    print("125 rooted counts per cell: 32,31,31,31,32; all 125 child sums at size 625 agree")
    return square_count, pentagon_count, seam_count, diam


def zero_rectangles(rows):
    n = len(rows)
    return sum((rows[i][a] - rows[j][a] - rows[i][b] + rows[j][b]) % 5 == 0
               for i, j in combinations(range(n), 2)
               for a, b in combinations(range(n), 2))


def check_zeckendorf_language():
    def block(v):
        for _ in range(4):
            out = [[0]*5 for _ in range(2)]
            for j in range(5):
                out[0][2*j % 5] += v[0][j] + v[1][j]
                out[1][(2*j+1) % 5] += v[0][j]
            v = out
        return v

    def normalize(v):
        return [[x-row[4] for x in row] for row in v]

    initial = [[1, 0, 0, 0, 0], [0, 0, 0, 0, 0]]
    drift = [[0, -1, 0, 0, 0], [0, 0, -1, -1, 0]]
    require(normalize(block(drift)) == drift, "fixed Zeckendorf drift")
    v = initial
    fib = [0, 1]
    for _ in range(73):
        fib.append(fib[-1] + fib[-2])
    for k in range(19):
        expected = [[x+k*y for x, y in zip(a, b)] for a, b in zip(initial, drift)]
        require(normalize(v) == expected, "Zeckendorf bank differences")
        size = sum(map(sum, v))
        require(size == fib[4*k+2], "number of admissible words")
        require(5*(v[0][0]+v[1][0])-size == 3*k+4, "Zeckendorf trace")
        v = block(v)


def latin_census():
    symbols = tuple(range(5))
    choices = list(permutations(symbols))
    hist = Counter()

    def extend(rows):
        if len(rows) == 5:
            hist[zero_rectangles(rows)] += 1
            return
        for row in choices:
            if row[0] != len(rows):
                continue
            if all(all(row[j] != old[j] for j in range(5)) for old in rows):
                extend(rows + [row])

    extend([symbols])
    require(hist == {20: 5, 32: 50, 100: 1}, "Latin census")
    require(zero_rectangles([[i*j for j in symbols] for i in symbols]) == 0,
            "Hoffman–Singleton rectangle test")
    return dict(sorted(hist.items()))


def magic_census():
    hist = Counter()
    for e, p, q in product(range(5), repeat=3):
        rows = [[e+p, e-p-q, e+q], [e-p+q, e, e+p-q], [e-q, e+p+q, e-p]]
        if all(x % 5 in (0, 1, 4) for row in rows for x in row):
            require(p*q % 5 == 0 and (e == 0 or (p == 0 and q == 0)),
                    "magic residue condition")
            hist[e, zero_rectangles(rows)] += 1
    require(hist == {(0, 3): 4, (0, 9): 1, (1, 9): 1, (4, 9): 1},
            "magic residue census")
    return dict(sorted(hist.items()))


if __name__ == "__main__":
    print("Torus (squares, pentagons, Petersen seams, diameter):", check_torus())
    print("Reduced Latin squares by zero rectangles:", latin_census())
    print("Magic residue charts by (center, zero rectangles):", magic_census())
    check_zeckendorf_language()
    print("No-adjacent-one trace at length 4k: 3k+4")
