"""Ordered pentagons <-> rooted tables, with exact integer and residue checks.

In the tables used here, the chosen endpoint branches are 0 and 2.
Branch 1 is the comparison center. All entries in a table have source
branch smaller than target branch. See W.md, ROWS.md and ISOLATION.md.
"""
from collections import Counter
from itertools import combinations, permutations
from math import comb, isqrt
from fano import after, inverse, recover, require


def to_cells(tables, n=56):
    """Reroot as in ISOLATION.md, assuming validated tables. Return W and color names."""
    def path(u, v):
        return tables[u, v] if u < v else inverse(tables[v, u])

    p = path(2, 0)
    cells = {}
    branches = [1] + list(range(3, n+1))
    for k in branches:
        cells[k] = list(zip(path(k, 0), after(p, path(k, 2))))
    color = {u: k for k in branches for u in cells[k]}
    require(set(color) == set(permutations(range(n), 2)), "not a Latin board")
    w = {u: set() for u in color}
    for k, h in combinations(branches, 2):
        for i, j in enumerate(tables[k, h]):
            u, v = cells[k][i], cells[h][j]
            w[u].add(v)
            w[v].add(u)
    return w, color


def ordered_rows(w, n=56):
    """Check the ordered lists, girth, and a sufficient number of cubic rows modulo 71."""
    labels = set(range(n))
    cells = set(permutations(labels, 2))
    require(set(w) == cells, "wrong cell names")
    for (a, b), row in w.items():
        allowed = labels-{a, b}
        require(len(row) == n-2 and {x for x, _ in row} == {y for _, y in row} == allowed,
                "incomplete or repeated projection")
        require(all((a, b) in w[v] for v in row), "asymmetric relation")
    for u, row in w.items():
        seen = set(row)
        for z in row:
            other = w[z]-{u}
            require(not seen.intersection(other), "triangle or quadrilateral")
            seen.update(other)
    s = (1+isqrt(1+4*n))//2
    require(2 <= n <= 72 and s*(s-1) <= n, "unsupported size")
    for b in range(1, n-s):
        u = (0, b)
        two = Counter(z for v in w[u] for z in w[v])
        scores = Counter()
        for v, weight in two.items():
            scores[v] += 2*weight
            for z in w[v]:
                scores[z] += weight
        for x, y in cells - w[u] - {u}:
            if (scores[x, y] - (n-4) - (0 == y) - (b == x)) % 71:
                raise ValueError(("cubic residue", u, (x, y)))


def reconstruct(w, n=56):
    """Build a labeled matching system in the 0,1,2 comparison gauge."""
    ordered_rows(w, n)
    cells = set(w)
    groups = [1]+list(range(3, n+1))
    color = {}
    p = {}
    for b, k in enumerate(groups, start=1):
        u = (0, b)
        far = cells - w[u] - set().union(*(w[v] for v in w[u]))
        block = {u} | {z for z in far if z[0] != 0 and z[1] != b}
        require(len(block) == n and color.keys().isdisjoint(block), "code size or overlap")
        require({i for i, _ in block} == {j for _, j in block} == set(range(n)),
                "not a transversal")
        color.update({z: k for z in block})
        p[k] = [j for i, j in sorted(block)]
    # First identify C labels with A via the direct edge. Then relabel C so
    # the maps 0->1 and 1->2 are both the identity as required by fano.decode.
    h = inverse(p[1])
    tables = {(0, 2): h}
    for k in groups:
        tables[0, k] = list(range(n))
        if k == 1:
            tables[1, 2] = list(range(n))
        else:
            tables[2, k] = inverse(after(h, p[k]))
    for i, j in combinations(groups, 2):
        table = []
        for a in range(n):
            opts = [z[0] for z in w[a, p[i][a]] if color[z] == j]
            require(len(opts) == 1, "not a matching between colors")
            table.append(opts[0])
        tables[i, j] = table
    require(all(sorted(t) == list(range(n)) for t in tables.values()), "nonpermutation")
    out = recover(n+1, tables)
    require(out.status == "complete", "failed all routes")
    require(to_cells(out.tables, n)[0] == w, "failed ordered replay")
    return out.tables


def profiles(w, n=56):
    """Sparse weights e_x, q_x across all quartets avoiding one fixed branch."""
    e, q = Counter(), Counter()
    for u, row in w.items():
        for z in row:
            if u < z:
                e[frozenset((*u, *z))] += 1
        for v, z in combinations(row, 2):
            support = frozenset((*v, *z, u[1]))
            if len(support) == 4:
                q[support] += 1
            elif len(support) == 3:
                for extra in set(range(n))-support:
                    q[support | {extra}] += 1
    assert sum(e.values()) == comb(n, 2)*(n-2)
    return e, q
