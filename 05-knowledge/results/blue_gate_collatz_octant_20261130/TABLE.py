"""Independent graph-symmetry and valuation-overlap certificates (pynauty)."""

from itertools import permutations, product
from math import gcd

import pynauty


def targets(q, x, k):
    inv = pow(2, -k, q)
    return tuple((3 * x + sign) * inv % q for sign in (-1, 1))


def arc_graph(q, menu, signed=False):
    """Use a color per menu letter; each (source,letter) owns one incidence vertex."""
    if len(menu) == 1 and not signed:
        return pynauty.Graph(q, directed=True,
                             adjacency_dict={x: list(targets(q, x, menu[0])) for x in range(q)})
    adjacency = {x: [] for x in range(q)}
    colors = [set(range(q))]
    for k in menu:
        selectors = [(0,), (1,)] if signed else [(0, 1)]
        for i, selector in enumerate(selectors):
            if k == menu[0] and i == 0:
                for x in range(q):
                    row = targets(q, x, k)
                    adjacency[x].extend(row[s] for s in selector)
                continue
            color = set()
            for x in range(q):
                port = len(adjacency)
                adjacency[x].append(port)
                row = targets(q, x, k)
                adjacency[port] = [row[s] for s in selector]
                color.add(port)
            colors.append(color)
    return pynauty.Graph(len(adjacency), directed=True, adjacency_dict=adjacency,
                         vertex_coloring=colors)


def group_order(graph):
    _, mantissa, exponent, _, _ = pynauty.autgrp(graph)
    return round(mantissa * 10**exponent)


def split(q):
    e, m = 0, q
    while m % 3 == 0:
        e, m = e + 1, m // 3
    return e, m


def require(ok, item):
    if not ok:
        raise AssertionError(item)


def main():
    moduli = (3, 5, 7, 9, 11, 15, 17, 19, 21, 25, 27)
    for q in moduli:
        e, m = split(q)
        dummy_count = m * (3**(e - 1) - 1) // 2 if e else 0
        by_slope, by_graph = {}, {}
        for k in range(1, 13):
            graph = arc_graph(q, [k])
            group = group_order(graph)
            require(group == 2*gcd(q, 2**k - 3)*6**dummy_count, (q, k, group))
            slope, cert = pow(2, k, m), pynauty.certificate(graph)
            require(by_slope.setdefault(slope, cert) == cert, (q, k, 'same phase'))
            require(by_graph.setdefault(cert, slope) == slope, (q, k, 'different phases'))
        for k in (1, 2, 4):
            for signed in (False, True):
                group = group_order(arc_graph(q, [k, k + 1], signed))
                expected = (1 if signed else 2) * 6**(q // 9 if q % 9 == 0 else 0)
                require(group == expected, (q, k, signed, group))
        print(q, 'single at k=1', group_order(arc_graph(q, [1])),
              'joint 1,2', group_order(arc_graph(q, [1, 2])))

    for q, predicted in ((9, 2), (27, 3)):
        triples = [tuple(base + j*(q//3) for j in range(3)) for base in range(0, q//3, 3)]
        symmetries = 0
        for images in product(*(permutations(triple) for triple in triples)):
            perm = list(range(q))
            for triangle, image in zip(triples, images):
                for x, y in zip(triangle, image):
                    perm[x] = y
            if all(perm[x*y % q] == perm[x]*perm[y] % q for x in range(q) for y in range(q)):
                symmetries += 1
        require(symmetries == predicted, (q, symmetries))
        print(q, 'multiplication stabilizer', symmetries)

    count = 0
    for n in range(3, 54, 2):
        q = 3*n
        for k in (1, 2, 3):
            early = [set(targets(q, x, k)) for x in range(n)]
            for t in range(1, 8):
                late = [set(targets(q, x, k+t)) for x in range(n)]
                j = (2**t - (-1)**t) // 3
                for x in range(n):
                    found = {z for z in range(n) if early[x] & late[z]}
                    predicted = {(2**t*x + sign*j) % n for sign in (-1, 1)}
                    require(found == predicted, (q, k, t, x))
                    count += 1
    print('Jacobsthal source rows checked:', count)

    for q in range(3, 100, 2):
        inv2 = pow(2, -1, q)
        mirror = lambda x: (inv2-x) % q
        for k in range(1, 16):
            answers = []
            for before, after in ((0, 1), (1, 1), (0, 0)):
                agrees = all(mirror(targets(q, x, k)[before]) == targets(q, mirror(x), k)[after]
                             for x in range(q))
                answers.append(agrees)
            require(answers == [(2**k-r) % q == 0 for r in (3, 7, -1)], (q, k))
    print('Blue reflection checks passed.')


if __name__ == '__main__':
    main()
