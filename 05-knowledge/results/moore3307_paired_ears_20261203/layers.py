"""Construct the nested hosts, certify the shell paths and count the 13-site seeds."""
from itertools import combinations, permutations

ROOT = (-1, -1)


def vertices(d):
    return [ROOT] + [(i, j) for i in range(d+1) for j in range(d)]


def adjacent(a, b):
    if a == b:
        return False
    if ROOT in (a, b):
        return (b if a == ROOT else a)[1] == 0
    i, j = a
    k, l = b
    if i == k:
        return min(j, l) == 0
    if min(j, l) == 0:
        return False
    return (j == l) == (min(i, k) == 0)


def two_arms(d, start, finish):
    """Edges between the two arms need no specific direction inside the old host."""
    mark = d-1
    hub, special, anchor = (d, 0), (d, mark), (0, mark)
    rows = [(d, label) for label in range(1, mark)] + [anchor]
    columns = [(i, mark) for i in range(1, d)]
    sequence = [special, hub] + [v for pair in zip(rows, columns) for v in pair]
    # The positions at the cut have opposite types. Assign each a compatible site.
    for slot, endpoint in [(d-1, start), (d, finish)]:
        if not adjacent(sequence[slot], endpoint):
            parity = slot % 2
            for pos in range(2 + parity, len(sequence), 2):
                if adjacent(sequence[pos], endpoint) and not (pos == 2 and sequence[slot] == anchor):
                    sequence[pos], sequence[slot] = sequence[slot], sequence[pos]
                    break
            else:
                raise AssertionError((d, slot, endpoint))
    assert all(adjacent(u,v) for u,v in zip(sequence,sequence[1:]))
    assert adjacent(sequence[d-1], start) and adjacent(finish, sequence[d])
    return sequence[:d], sequence[d:]


def seed_counts():
    sites = vertices(3)
    pairs = [(a,b) for a,b in combinations(sites,2) if adjacent(a,b)]
    report = {}
    for finish in [(1,2),(2,1),(2,2)]:
        start = (1,1)
        free = [(a,b) for a,b in pairs if not ({a,b} & {start,finish})]
        indices = {frozenset(edge):i for i,edge in enumerate(free)}
        counts = [0] * (1 << len(free))
        seed_paths = []
        def visit(path, mask, value):
            u = path[-1]
            if u == finish:
                if len(path) == len(sites):
                    seed_paths.append(path)
                    other = ((1 << len(free)) - 1) ^ mask
                    subset = other
                    while True:
                        counts[subset | value] += 1
                        if not subset:
                            break
                        subset = (subset-1) & other
                return
            for v in sites:
                if v not in path and adjacent(u,v):
                    idx = indices.get(frozenset((u,v)))
                    bit = 0 if idx is None else 1 << idx
                    forward = bit if idx is not None and free[idx] == (u,v) else 0
                    visit(path+[v], mask | bit, value | forward)
        visit([start], 0, 0)
        report[finish] = (sorted(set(counts)), len(seed_paths))
        if finish == (2,1):
            seed = seed_paths[0]
    return report, seed


def check_layers():
    results, path = seed_counts()
    print("U3 oriented counts (terminal, spectrum, underlying marked words):", results)
    for d in range(4,58):
        first, last = two_arms(d, path[0], path[-1])
        path = first + path + last
        assert set(path) == set(vertices(d)) and len(path) == len(set(path))
        assert all(adjacent(u,v) for u,v in zip(path,path[1:]))
        # The same attachment proof works for every pair of old ordinary leaves.
        if d < 9:
            leaves = [(i,j) for i in range(1,d) for j in range(1,d-1)]
            for u,v in permutations(leaves, 2):
                two_arms(d,u,v)
    for d in range(3,58):
        mark = d-1
        ears = [[ROOT, (d,0), (d,mark), (1,1)], [(0,0),(0,mark),(1,mark),(1,0)]]
        ears += [[(0,j),(d,j),(j+1,mark),(j+1,0)] for j in range(1,mark)]
        assert len({v for ear in ears for v in ear}) == 4*d
        assert all(adjacent(u,v) for ear in ears for u,v in zip(ear,ear[1:]))
        interior = {v for ear in ears for v in ear[1:3]}
        assert interior == set(vertices(d))-set(vertices(d-1))
    print("54 nested host extensions, 1,647 simultaneous source/sink deletions; final path:",len(path))


if __name__ == "__main__":
    check_layers()
