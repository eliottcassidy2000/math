"""Build both sparse directed spanning words through an induced six-cycle."""
from collections import Counter
from itertools import permutations

from routing_check import cycles, hoffman_singleton


def two_path_gate(graph, root, permutation=None):
    heads = sorted(graph[root])
    if permutation is not None:
        heads = [heads[i] for i in permutation]
    d = len(heads)
    m = d-1
    fibres = [sorted(graph[h]-{root}) for h in heads]
    labels = list(range(m))
    assert all(len(f) == m for f in fibres)

    def matching(i, j):
        table = []
        for x in fibres[i]:
            destinations = [k for k, y in enumerate(fibres[j]) if y in graph[x]]
            assert len(destinations) == 1
            table.append(destinations[0])
        assert sorted(table) == labels
        return table

    # Ordinary order is B=0,...,A=d-3, then the two discarded heads X,Y.
    A, X, Y = d-3, d-2, d-1
    ax, xy, yb, ab = matching(A, X), matching(X, Y), matching(Y, 0), matching(A, 0)
    gauge = [labels]
    for i in range(A):
        table = matching(i, i+1)
        gauge.append([table[j] for j in gauge[-1]])

    def end(s):
        return yb[xy[s]]

    # A_slot[s] and B_slot[s] use the detour routes as their common coordinate.
    a_slot = [ax.index(s) for s in labels]
    b_slot = [end(s) for s in labels]
    qmap = [b_slot.index(ab[a_slot[p]]) for p in labels]
    assert all(q != p for p, q in enumerate(qmap))
    for p, q in enumerate(qmap):
        effective = [end(ax[j]) for j in labels]
        effective[a_slot[p]], effective[a_slot[q]] = b_slot[q], b_slot[p]
        sigma = [effective[i] for i in gauge[-1]]
        if sigma != labels:
            break
    else:
        raise AssertionError("all composite seams are the identity")
    blank = b_slot[p]  # The ghost from A_slot[q] would enter B_slot[p].
    assert effective[a_slot[q]] == blank and ab[a_slot[p]] == b_slot[q]
    w = labels.copy()
    vacancies = []

    def current():
        return [sigma[i] for i in w]

    def swap(token):
        assert token != blank
        vacancies.append((w[blank], w[token]))
        w[blank], w[token] = w[token], w[blank]

    c = len(cycles(sigma))
    for component in cycles(sigma):
        if blank not in component:
            swap(component[0])
    assert len(cycles(current())) == 1
    two = c % 2 == 0
    pad = next(a for a in labels if a != blank)
    while len(vacancies) < d-3-int(two):
        swap(pad)
        swap(pad)
    if two:
        swap(next(a for a in labels if a not in (blank, current().index(blank))))
    swap(current().index(blank))
    assert len(vacancies) == d-2 and current()[blank] == blank
    assert gauge[-1][vacancies[-1][1]] == a_slot[q]

    def leaf(i, slot):
        return fibres[i][gauge[i][slot]]

    successor = {}
    detours = 0
    for i, (u, v) in enumerate(vacancies):
        successor[leaf(i, v)] = heads[i]
        successor[heads[i]] = leaf(i, u)
        for k in labels:
            if k == v:
                continue
            x = leaf(i, k)
            if i != A:
                successor[x] = leaf(i+1, k)
                continue
            s = ax[gauge[i][k]]
            if s == p:
                successor[x] = fibres[0][b_slot[q]]
            else:
                assert s != q
                z, t = fibres[X][s], fibres[Y][xy[s]]
                successor[x], successor[z], successor[t] = z, t, fibres[0][b_slot[s]]
                detours += 1
    assert detours == m-2
    if two:
        # The two last heads lie on different circuits. Use their unused seam edge.
        i, j = A-1, A
        a, b = leaf(i, vacancies[i][1]), successor[heads[j]]
        successor[a] = b
        del successor[heads[j]]
        first_head = heads[i]
    else:
        first_head = heads[0]
        source = next(x for x in successor if successor[x] == first_head)
        del successor[source]
    successor[root] = first_head
    outer = [root]
    while outer[-1] in successor:
        assert len(outer) < len(graph)
        outer.append(successor[outer[-1]])
    ring = [heads[X], fibres[X][p], fibres[Y][xy[p]], heads[Y],
            fibres[Y][xy[q]], fibres[X][q]]
    assert len(outer) == len(set(outer)) == len(graph)-6
    assert set(outer).isdisjoint(ring) and len(set(ring)) == 6
    assert all(y in graph[x] for x, y in zip(outer, outer[1:]))
    assert all(graph[x] & set(ring) == {ring[(i-1) % 6], ring[(i+1) % 6]}
               for i, x in enumerate(ring))
    assert set(ring) & graph[root] == {heads[X], heads[Y]}
    directed_ring = set(zip(ring, ring[1:] + ring[:1]))
    words = [perm for perm in permutations(ring)
             if perm[-1] in graph[root] and all(arc in directed_ring for arc in zip(perm, perm[1:]))]
    assert len(words) == 2
    return c, detours


def synthetic(d, monodromy):
    # Only the required ring and four seam matchings are needed in this local control.
    m, A, X, Y = d-1, d-3, d-2, d-1
    root = d+d*m
    g = [set() for _ in range(root+1)]

    def edge(x, y):
        g[x].add(y)
        g[y].add(x)

    def leaf(i, s):
        return d+i*m+s

    for i in range(d):
        edge(root, i)
        for s in range(m):
            edge(i, leaf(i, s))
            dst = monodromy[s] if i == A-1 else s
            edge(leaf(i, s), leaf((i+1) % d, dst))
    for s in range(m):
        edge(leaf(A, s), leaf(0, s ^ 1))  # qmap consists entirely of transpositions.
    return g, root


if __name__ == "__main__":
    hs = hoffman_singleton()
    controls = Counter()
    for root in range(50):
        for shift in range(7):
            controls[two_path_gate(hs, root, [(i+shift) % 7 for i in range(7)])[0]] += 1
    print("Hoffman–Singleton: 350 roots/orders, effective cycle counts", dict(sorted(controls.items())))
    results = Counter()
    for length in range(1, 57):
        sigma = list(range(56))
        sigma[:length] = sigma[1:length] + [0]
        g, root = synthetic(57, sigma)
        c, detours = two_path_gate(g, root)
        assert detours == 54
        results[c % 2] += 1
    print("degree 57: 56 stress cases, two paths in all; parity counts", dict(results))
