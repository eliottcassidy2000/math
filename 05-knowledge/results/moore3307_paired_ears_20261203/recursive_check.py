"""Exact certificates for paired-terminal cells in the undirected 3,307-site host."""
from itertools import combinations, groupby, permutations
from functools import lru_cache
from pathlib import Path
from random import Random
from runpy import run_path

HERE = Path(__file__).resolve().parent
RING = HERE.parent / "moore57_oriented_supergraphs_20261202" / "routing_check.py"
BRANCHES = 58
WIDTH = 56
ROOT = BRANCHES * (WIDTH + 1)


def branch(x):
    if BRANCHES <= x < ROOT:
        return (x - BRANCHES) // WIDTH
    return -1


def slot(x):
    return (x - BRANCHES) % WIDTH


def edge(u, v):
    if ROOT in (u, v):
        return min(u, v) < BRANCHES
    if min(u, v) < BRANCHES:
        return min(u, v) == branch(max(u, v))
    a, b = branch(u), branch(v)
    return a != b and ((slot(u) == slot(v)) == (0 in (a, b)))


def host_path(groups):
    offsets = [0] + [(i-1) % WIDTH for i in range(1, BRANCHES)]
    for start in groups:
        offsets[start+4] = offsets[start+2]
    matchings = [[(a + offsets[(i+1) % BRANCHES] - offsets[i]) % WIDTH
                  for a in range(WIDTH)] for i in range(BRANCHES)]
    path = run_path(str(RING))["route"](matchings, list(range(WIDTH)))
    assert sorted(path) == list(range(ROOT+1))
    assert all(edge(x, y) for x, y in zip(path, path[1:] + path[:1]))
    return path


def runs(path):
    return [list(items) for normal, items in groupby(path, lambda x: branch(x) > 0) if normal]


def orientation_spectrum(n, missing=(0, 2)):
    """Accumulate all orientations compatible with each possible spanning word."""
    edges = [e for e in combinations(range(n), 2) if e != missing]
    where = {e: 1 << i for i, e in enumerate(edges)}
    counts = [0] * (1 << len(edges))
    for word in permutations(range(n)):
        free = len(counts)-1
        required = 0
        for x, y in zip(word, word[1:]):
            bit = where.get((min(x, y), max(x, y)))
            if bit is None:
                break
            free ^= bit
            if x > y:
                required |= bit
        else:
            subset = free
            while True:
                counts[required | subset] += 1
                if not subset:
                    break
                subset = (subset-1) & free
    return counts, where


def clique(vertices):
    return all(edge(x, y) for x, y in combinations(vertices, 2))


def verify_cells():
    base = host_path([])
    ordinary = runs(base)
    capacities = {size: sum(max(0, (len(line)-2)//size) for line in ordinary)
                  for size in (5, 6)}
    assert len(ordinary) == 112 and sum(map(len, ordinary)) == 3192
    assert capacities == {5: 551, 6: 450}
    for line in ordinary:
        absent = {pair for pair in combinations(line, 2) if not edge(*pair)}
        assert absent <= {(line[0], line[-1])}
    print("Ordinary runs:", len(ordinary), "independent cells:", capacities)

    starts = (8, 18, 28, 38, 48)
    path = host_path(starts)
    total = 0
    used = set()
    for i in range(len(path)-9):
        cell = path[i:i+10]
        labels = list(map(branch, cell))
        if labels[0] > labels[-1]:
            labels.reverse()
            cell.reverse()
        if labels[0] not in starts or labels != list(range(labels[0], labels[0]+10)):
            continue
        assert not used.intersection(cell)
        used.update(cell)
        forbidden = [(a, b) for a, b in combinations(range(10), 2)
                     if not edge(cell[a], cell[b])]
        assert forbidden == [(2, 4)]
        total += 1
    assert total == 236
    counts, masks = orientation_spectrum(6)
    assert set(counts) == set(range(35)) | {36}
    assert counts[0] == 1 and counts[masks[0, 4]] == 7
    print("Protected 10-site cells:", total, "6-site spectra:", sorted(set(counts)))

    # One defective band leaves a long unbroken clique for the independent second switch.
    path = host_path([1])
    candidates = [path[i:i+10] for i in range(len(path)-9)
                  if list(map(branch, path[i:i+10])) in (list(range(1, 11)), list(range(10, 0, -1)))]
    large = next(line for line in runs(path) if len(line) == 57)
    clique_part = [x for x in large if 6 <= branch(x) <= 57]
    assert len(clique_part) == 52 and clique(clique_part)
    pos = path.index(clique_part[0])
    assert path[pos:pos+52] == clique_part
    broken = next(cell for cell in candidates if set(cell).isdisjoint(clique_part))
    assert len(broken) == 10 and len(set(broken) & set(clique_part)) == 0
    counts5, masks5 = orientation_spectrum(5)
    assert counts5[0] == 1 and counts5[masks5[0, 4]] == 7
    print("Disjoint certified cells: single defective ten and a clique of 52;",
          "Fermat product", 7*(2**16+1))



def check_switch_square():
    """Independently count the two local switches, including all paired deletions."""
    first = list(range(9))
    second = list(range(9, 17))
    base = set(combinations(first, 2)) | set(combinations(second, 2)) | {(8, 9)}
    base.remove((2, 4))
    for seven in (False, True):
        for five in (False, True):
            arcs = base.copy()
            for change, edge_to_flip in ((seven, (2, 6)), (five, (11, 14))):
                if change:
                    arcs.remove(edge_to_flip)
                    arcs.add(edge_to_flip[::-1])
            for deleted in (set(), {1, 7}, {10, 15}, {1, 7, 10, 15}):
                vertices = set(first+second) - deleted
                available = sum(1 << v for v in vertices)
                @lru_cache(maxsize=None)
                def from_site(u, remaining):
                    if not remaining:
                        return 1
                    return sum(from_site(v, remaining ^ (1 << v)) for v in vertices
                               if remaining & (1 << v) and (u, v) in arcs)
                total = sum(from_site(v, available ^ (1 << v)) for v in vertices)
                assert total == (7 if seven else 1) * (5 if five else 1)
    print("All 16 orientations/deletions in the marked two-switch example verified")


def verify_leaf_deletion():
    """Compare physical enumeration with erasing the root and heads on U_3."""
    d, w = 4, 2
    root = d + d*w
    leaves = list(range(d, root))
    def owner(x):
        return (x-d)//w
    edges = []
    for u, v in combinations(range(root+1), 2):
        if v == root:
            present = u < d
        elif u < d:
            present = v >= d and owner(v) == u
        else:
            i, j = owner(u), owner(v)
            present = i != j and ((u % w == v % w) == (0 in (i, j)))
        if present:
            edges.append((u, v))
    rng = Random(3307)
    def solve(arcs):
        out = {u: {v for a, v in arcs if a == u} for u in range(root+1)}
        @lru_cache(maxsize=None)
        def count(u, mask):
            if not mask:
                return int(u in leaves)
            return sum(count(v, mask ^ (1 << v)) for v in out[u] if mask & (1 << v))
        return sum(count(u, (1 << (root+1))-1 ^ (1 << u)) for u in leaves)
    def compressed(arcs):
        total = 0
        for word in permutations(leaves):
            steps = list(zip(word, word[1:]))
            same = [(u, v) for u, v in steps if owner(u) == owner(v)]
            used = {owner(u) for u, v in same}
            if len(used) != d-2 or len(same) != len(used):
                continue
            if any((u, owner(u)) not in arcs or (owner(u), v) not in arcs for u, v in same):
                continue
            for a, b in steps:
                i, j = owner(a), owner(b)
                if i == j or i in used or j in used:
                    continue
                bridge = ((a, i), (i, root), (root, j), (j, b))
                if all(e in arcs for e in bridge) and all(
                        (u, v) in arcs for u, v in steps if (u, v) != (a, b) and owner(u) != owner(v)):
                    total += 1
        return total
    bidirected = {(a, b) for e in edges for a, b in (e, e[::-1])}
    cases = [bidirected]
    # A transitive orientation along a spanning word supplies a positive sparse control.
    def find(path):
        if len(path) == root+1:
            return path if path[-1] in leaves else None
        for v in range(root+1):
            if v not in path and (path[-1], v) in bidirected:
                hit = find(path+[v])
                if hit:
                    return hit
    witness = next(word for leaf in leaves if (word := find([leaf])))
    cases.append({(a, b) for a, b in bidirected if witness.index(a) < witness.index(b)})
    forced = set(zip(witness, witness[1:]))
    for trial in range(8):
        arcs = {e if rng.randrange(2) else e[::-1] for e in edges}
        if trial % 2 == 0:
            arcs.difference_update(e[::-1] for e in forced)
            arcs.update(forced)
        cases.append(arcs)
    totals = [solve(arcs) for arcs in cases]
    assert totals == [compressed(arcs) for arcs in cases] and totals[1] == 1
    print("Leaf reduction on U3, eight native orientations plus bidirected/path controls:", totals)


if __name__ == "__main__":
    verify_cells()
    check_switch_square()
    verify_leaf_deletion()
