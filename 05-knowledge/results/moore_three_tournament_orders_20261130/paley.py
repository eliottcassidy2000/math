"""Unmarked decoding of the 10-address Paley chart and its 50-site repair."""
from itertools import combinations, product

LABELS = tuple(range(1, 11))
RESIDUES = {x * x % 11 for x in LABELS}


def base_arc(u, v):
    return (v - u) % 11 in RESIDUES


def cycle(vertices, arc):
    start = min(vertices)
    order, v = [], start
    while v not in order:
        order.append(v)
        a, b = [w for w in vertices if arc(v, w)]
        v = a if arc(a, b) else b
    assert v == start and len(order) == 5
    return order


def recover_base():
    score = {v: sum(base_arc(v, w) for w in LABELS) for v in LABELS}
    r = cycle([v for v in LABELS if score[v] == 5], base_arc)
    s = cycle([v for v in LABELS if score[v] == 4], base_arc)
    assert set(r) == RESIDUES
    autos = []
    for a, b in product(range(5), repeat=2):
        p = {r[i]: r[(i + a) % 5] for i in range(5)}
        p.update({s[i]: s[(i + b) % 5] for i in range(5)})
        if all(base_arc(p[u], p[v]) == base_arc(u, v) for u, v in combinations(LABELS, 2)):
            autos.append(p)
    anti_involutions = []
    for a in range(5):
        h = {r[i]: s[(a - i) % 5] for i in range(5)}
        h.update({v: k for k, v in h.items()})
        if all(base_arc(h[v], h[u]) == base_arc(u, v) for u, v in combinations(LABELS, 2)):
            anti_involutions.append(h)
    assert len(autos) == 5 and len(anti_involutions) == 1
    h, = anti_involutions
    assert all(h[v] == (-v) % 11 for v in LABELS)
    return r, h, autos


def construct():
    r, h, autos = recover_base()
    pos = {u: i for i, u in enumerate(r)}
    sites = list(product(LABELS, range(5)))

    def contact(p, q):
        (u, x), (v, y) = p, q
        if (u in pos) == (v in pos):
            return False
        if u not in pos:
            return contact(q, p)
        d = pos[h[v]] - pos[u]
        return (y - x - 2 * d * d) % 5 == 0

    arrows = {p: set() for p in sites}
    expected = set()
    flipped = 0
    for p, q in combinations(sites, 2):
        (u, x), (v, y) = p, q
        lex_arc = base_arc(u, v) if u != v else (y - x) % 5 in (1, 2)
        cross_edge = contact(p, q)
        flipped += cross_edge
        if lex_arc ^ cross_edge:
            arrows[p].add(q)
        else:
            arrows[q].add(p)
        steps = (1, 4) if u in pos else (2, 3)
        if cross_edge or (u == v and (y - x) % 5 in steps):
            expected.add(frozenset((p, q)))
    assert flipped == 125
    for a in autos:
        for shift in range(5):
            perm = {p: (a[p[0]], (p[1] + shift) % 5) for p in sites}
            if any(perm[p] == p for p in sites):
                assert all(perm[p] == p for p in sites)
            assert all(perm[q] in arrows[perm[p]] for p in sites for q in arrows[p])
    return arrows, expected


def decode(arrows):
    """Use only the final tournament relation."""
    def arc(p, q):
        return q in arrows[p]

    fibers = {}
    assert {len(vs) for vs in arrows.values()} == {23, 26}
    for score in (23, 26):
        shore = {p for p in arrows if len(arrows[p]) == score}
        remaining, groups = shore.copy(), []
        while remaining:
            p = min(remaining)
            group = {q for q in shore if sum(arc(p, z) != arc(q, z)
                     for z in shore - {p, q}) <= 3}
            assert len(group) == 5 and group <= remaining
            groups.append(cycle(group, arc))
            remaining -= group
        assert len(groups) == 5
        fibers[score] = groups
    edges = set()
    for score, step in ((23, 2), (26, 1)):
        for group in fibers[score]:
            for i, p in enumerate(group):
                edges.add(frozenset((p, group[(i + step) % 5])))
    for higher, lower in product(fibers[26], fibers[23]):
        rect = list(product(higher, lower))
        forward = sum(arc(p, q) for p, q in rect)
        assert forward in (5, 20)
        minority = [(p, q) for p, q in rect if arc(p, q) == (forward == 5)]
        assert len({p for p, _ in minority}) == len({q for _, q in minority}) == 5
        edges.update(frozenset(pair) for pair in minority)
    return edges


def active_counts():
    # In a projective direction the two inverse pairs each occur 2 mod 3 times.
    totals = {0}
    for _ in range(6):
        totals = {t + 2 * count for t in totals for count in range(2, 66, 3)
                  if t + 2 * count <= 130}
    return sorted(t for t in totals if (2 * t + 975) % 15 == 0)


def diagonal_control(active):
    """Actual group offsets for 130 free orbits, including every diagonal entry."""
    group = set(product(range(5), repeat=2))
    zero = (0, 0)
    neg = lambda u: ((-u[0]) % 5, (-u[1]) % 5)
    add = lambda u, v: ((u[0] + v[0]) % 5, (u[1] + v[1]) % 5)
    mul = lambda k, u: (k * u[0] % 5, k * u[1] % 5)
    directions = [(0, 1)] + [(1, i) for i in range(5)]
    a = active // 2
    counts = [2] * 6
    for j in range((a - 12) // 3):
        counts[j % 6] += 3
    axes = [v for v, n in zip(directions, counts) for _ in range(n)]
    assert len(axes) == a
    axes.extend([(0, 1)] * (65 - a))
    boards = [dict() for _ in range(130)]

    def remote(i, j, offsets):
        assert j + 65 not in boards[i]
        boards[i][65 + j] = set(offsets)
        boards[65 + j][i] = {neg(u) for u in offsets}

    forbidden = {k % 65 for k in (0, 1, -1, a - 1, 1 - a, 64 - a, a - 64)}
    shifts = [k for k in range(65) if k not in forbidden][:48]
    for i, g in enumerate(axes):
        h = (0, 1) if g[1] == 0 else (1, 0)
        if i < a:
            boards[i][i] = {g, neg(g)}
            boards[65 + i][65 + i] = {mul(2, g), mul(-2, g)}
        remote(i, i, {add(mul(d, h), mul(2*d*d, g)) for d in range(5)})
        start, stop = (0, a) if i < a else (a, 65)
        for jump, scale in [(1, 1), (-1, 2)]:
            j = start + (i - start + jump) % (stop - start)
            offsets = {zero} if i < a else {zero, mul(scale, g)}
            remote(i, j, offsets)
        for k in shifts:
            remote(i, (i + k) % 65, {zero})
    for i, row in enumerate(boards):
        assert sum(map(len, row.values())) == 57
        local = row.get(i, set())
        coeff = {g: int(g in local) for g in group}
        for j, offsets in row.items():
            for u, v in product(offsets, repeat=2):
                delta = add(u, neg(v))
                coeff[delta] += 1
                if i != j:
                    assert delta not in local
        assert coeff.pop(zero) == 57 and set(coeff.values()) == {1}
    omitted = sum(65 - len(set(boards[i]) - {i}) for i in range(65))
    assert omitted * 625 == 568750


def main():
    arrows, expected = construct()
    reconstructed = decode(arrows)
    assert expected == reconstructed and len(reconstructed) == 175
    neighbors = {p: set() for p in arrows}
    for p, q in reconstructed:
        neighbors[p].add(q)
        neighbors[q].add(p)
    assert all(len(vs) == 7 for vs in neighbors.values())
    assert all(len(neighbors[p] & neighbors[q]) == int(q not in neighbors[p])
               for p, q in combinations(neighbors, 2))
    assert active_counts() == [30, 60, 90, 120]
    print('Paley puncture: five automorphisms, one anti-involution.')
    print('125 flips, scores 23 and 26. All 175 edges decoded and 1,225 pairs checked.')
    print('All 25 two-coordinate translations act freely apart from the identity.')
    for active in active_counts():
        diagonal_control(active)
    print('Conditional active counts:', active_counts())
    print('Four 3250-site controls: all 130 diagonal group-ring identities pass;')
    print('each has at least 568,750 unordered pairs farther apart than two.')


if __name__ == '__main__':
    main()
