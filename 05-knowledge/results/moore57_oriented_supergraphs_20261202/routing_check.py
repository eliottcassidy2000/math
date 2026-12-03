"""Build and check a Hamiltonian cycle in a ring of arbitrary branch matchings."""
from itertools import permutations, combinations
from random import Random


def cycles(perm):
    unseen = set(range(len(perm)))
    result = []
    while unseen:
        x = min(unseen)
        orbit = []
        while x in unseen:
            unseen.remove(x)
            orbit.append(x)
            x = perm[x]
        result.append(orbit)
    return result


def route(matchings, chord):
    d = len(matchings)
    m = len(chord)
    assert m >= 3 and d >= max(4, m)
    labels = list(range(m))
    assert all(sorted(p) == labels for p in [*matchings, chord])
    gauge = [labels]
    for p in matchings[:-1]:
        gauge.append([p[a] for a in gauge[-1]])
    sigma = [matchings[-1][a] for a in gauge[-1]]
    initial = cycles(sigma)
    two_cycles = (len(initial)-d) % 2 != 0
    blank = 0
    if m == d:
        blank = next(i for i in labels if chord[i] != gauge[2][i])
    W = labels.copy()
    vacancies = []

    def current():
        return [sigma[i] for i in W]

    def step(token):
        assert token != blank
        vacancies.append((W[blank], W[token]))
        W[blank], W[token] = W[token], W[blank]

    if not two_cycles:
        target = gauge[2].index(chord[gauge[0][blank]])
        for via in labels:
            if via in (blank, target):
                continue
            step(W.index(via))
            step(W.index(target))
            if len(cycles(current())) <= d-2:
                break
            # In the equal-width case at most one intermediate gives the identity.
            W = labels.copy()
            vacancies.clear()
        assert len(vacancies) == 2

    for cycle in cycles(current()):
        if blank not in cycle:
            step(cycle[0])
    # Now the seam map is one m-cycle.
    if two_cycles:
        pad = next(x for x in labels if x != blank)
        while len(vacancies) < d-2:
            step(pad)
            step(pad)
        split = next(x for x in labels if x not in (blank, current().index(blank)))
        step(split)
        step(current().index(blank))
    else:
        split = current().index(blank)
        step(split)
        while len(vacancies) < d:
            step(split)
            step(split)
    assert len(vacancies) == d and current()[blank] == blank

    def leaf(i, a):
        return d + i*m + gauge[i][a]

    root = d+d*m
    successor = {}
    for i, (u, v) in enumerate(vacancies):
        successor[leaf(i, v)] = i
        successor[i] = leaf(i, u)
        j = (i+1) % d
        for k in labels:
            if k != v:
                successor[leaf(i, k)] = leaf(j, k if j else sigma[k])
    parts = cycles([successor[i] for i in range(root)])
    assert len(parts) == 1 + int(two_cycles)
    edges = {frozenset((x, y)) for x, y in successor.items()}
    if two_cycles:
        first = set(parts[0])
        i = next(i for i in range(d) if (i in first) != ((i+1) % d in first))
        j = (i+1) % d
        a = leaf(i, vacancies[i][1])
        b = successor[j]
        edges.remove(frozenset((a, i)))
        edges.remove(frozenset((j, b)))
    else:
        i, j = 0, 2
        a, b = successor[i], successor[j]
        edges.remove(frozenset((i, a)))
        edges.remove(frozenset((j, b)))
    for x, y in ((a, b), (i, root), (j, root)):
        edges.add(frozenset((x, y)))

    # Reconstruct the physical host directly in the original, ungauged coordinates.
    allowed = set()
    for i, p in enumerate(matchings):
        allowed.add(frozenset((root, i)))
        for a in labels:
            x = d+i*m+a
            allowed.add(frozenset((i, x)))
            allowed.add(frozenset((x, d+((i+1) % d)*m+p[a])))
    for a in labels:
        allowed.add(frozenset((d+a, d+2*m+chord[a])))
    assert edges <= allowed
    adjacency = [set() for _ in range(root+1)]
    for x, y in edges:
        adjacency[x].add(y)
        adjacency[y].add(x)
    assert all(len(row) == 2 for row in adjacency)
    sequence = [root]
    last, now = root, min(adjacency[root])
    while now != root:
        sequence.append(now)
        last, now = now, next(iter(adjacency[now]-{last}))
    assert len(sequence) == len(set(sequence)) == root+1
    return sequence


def hoffman_singleton():
    graph = [set() for _ in range(50)]
    def edge(i, j):
        graph[i].add(j)
        graph[j].add(i)
    for i in range(5):
        for x in range(5):
            a = 5*i+x
            edge(a, 5*i+(x+1) % 5)
            edge(25+a, 25+5*i+(x+2) % 5)
            for j in range(5):
                edge(a, 25+5*j+(x+i*j) % 5)
    return graph


def actual_chart(graph, root):
    heads = sorted(graph[root])
    fibres = [sorted(graph[h]-{root}) for h in heads]
    def matching(i, j):
        return [next(k for k, y in enumerate(fibres[j]) if y in graph[x]) for x in fibres[i]]
    d = len(heads)
    seq = route([matching(i, (i+1) % d) for i in range(d)], matching(0, 2))
    vertices = heads + sum(fibres, []) + [root]
    walk = [vertices[i] for i in seq]
    assert all(walk[(i+1) % len(walk)] in graph[x] for i, x in enumerate(walk))


def check_wedge_signs():
    edges = list(combinations(range(5), 2))
    all_edges = set(edges)
    tours = []
    for suffix in permutations(range(1, 5)):
        if suffix[0] > suffix[-1]:
            continue
        cycle = (0,) + suffix
        adjacent = {tuple(sorted((x, cycle[(i+1) % 5]))) for i, x in enumerate(cycle)}
        tours.append(adjacent)
    for mask in range(1 << len(edges)):
        negatives = {p for i, p in enumerate(edges) if mask >> i & 1}
        covered = set()
        for adjacent in tours:
            covered |= all_edges-adjacent if len(adjacent & negatives) % 2 else adjacent
        missed = all_edges-covered
        assert len(missed) <= 1
        if missed:
            special, = missed
            for triple in combinations(range(5), 3):
                negative = len(set(combinations(triple, 2)) & negatives) % 2 == 1
                assert negative == set(special).issubset(triple)


if __name__ == "__main__":
    check_wedge_signs()
    for d in (5, 7):
        slots = list(range(d-1))
        count = 0
        for seam in permutations(slots):
            # Even case ignores the chord. In the odd case only its image at the blank matters.
            for k in slots:
                route([slots]*(d-1)+[seam], slots[k:]+slots[:k])
                count += 1
        print(f"d={d}: {count} normalized seam/chord tests")
    for d, m in ((4, 3), (4, 4), (5, 5), (6, 4)):
        slots = list(range(m))
        for seam in permutations(slots):
            for k in range(int(d == m), m):
                route([slots]*(d-1)+[seam], slots[k:]+slots[:k])
    for root in range(50):
        actual_chart(hoffman_singleton(), root)
    rng = Random(57)
    d = 57
    m = d-1
    for c in range(1, m+1):
        # Every possible cycle count, with nontrivial physical slot relabelings per fibre.
        gauge = [rng.sample(range(m), m) for _ in range(d)]
        sigma = list(range(m))
        length = m-c+1
        sigma[:length] = [(j+1) % length for j in range(length)]
        raw = []
        for i in range(d):
            p = [0]*m
            for j, src in enumerate(gauge[i]):
                p[src] = gauge[(i+1) % d][j if i < d-1 else sigma[j]]
            raw.append(p)
        route(raw, rng.sample(range(m), m))
        slots = list(range(m))
        route([slots]*(m-1)+[sigma], slots[1:]+slots[:1])
    print("Hoffman–Singleton: all 50 roots; degree 57: 56 synthetic monodromy types")
