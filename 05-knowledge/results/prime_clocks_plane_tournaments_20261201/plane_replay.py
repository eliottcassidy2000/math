"""Exact finite palette and Eisenstein quotient checks for PLANE.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations


def compose(a, b):
    return tuple(a[x] for x in b)


def power(g, e):
    identity = tuple(range(len(g)))
    out = identity
    for _ in range(e):
        out = compose(g, out)
    return out


def cycle(n, labels):
    result = list(range(n))
    for i, a in enumerate(labels):
        result[a] = labels[(i + 1) % len(labels)]
    return tuple(result)


def generated(generators, identity):
    elements = {identity}
    frontier = [identity]
    while frontier:
        g = frontier.pop()
        for h in generators:
            v = compose(g, h)
            if v not in elements:
                elements.add(v)
                frontier.append(v)
    return elements


def palette_test(p, n):
    """All p-cycle choices for the second center, first cycle fixed."""
    identity = tuple(range(n))
    alpha = cycle(n, list(range(p)))
    powers = [power(alpha, j) for j in range(p)]
    survivors = Counter()
    examined = 0
    for support in combinations(range(n), p):
        for tail in permutations(support[1:]):
            examined += 1
            beta = cycle(n, (support[0],) + tail)
            tau = compose(beta, powers[-1])
            conjugates = [compose(powers[j], compose(tau, powers[-j % p]))
                          for j in range(p)]
            # The translations commute, and 1+zeta+...+zeta^(p-1) vanishes.
            if any(compose(tau, g) != compose(g, tau) for g in conjugates):
                continue
            product = identity
            for g in conjugates:
                product = compose(product, g)
            if product != identity:
                continue
            translations = generated(conjugates, identity)
            if any(sum(i != x for i, x in enumerate(compose(t, a))) != p
                   for a in powers[1:] for t in translations):
                continue
            survivors[len(translations)] += 1
    print(f"p={p}, palette={n}, second cycles={examined}, "
          f"survivors by translation order={dict(sorted(survivors.items()))}")
    return survivors


def metric_and_quotient():
    # omega^2+omega+1=0, with omega mapped to 2 in F_7.
    units = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]
    norm = lambda x, y: x*x - x*y + y*y
    image = lambda x, y: (x + 2*y) % 7
    assert all(norm(x, y) == 1 for x, y in units)
    assert {image(x, y) for x, y in units} == set(range(1, 7))
    # Multiplication by 2-omega sends 1,omega to (2,-1),(1,3).
    assert norm(2, -1) == 7 and 2*3 - (-1)*1 == 7
    assert image(2, -1) == image(1, 3) == 0
    assert (1-2) % 7 != 0  # the two center rotations induce a nonzero translation
    assert len(generated([tuple((2*x) % 7 for x in range(7)),
                          tuple((2*x-1) % 7 for x in range(7))],
                         tuple(range(7)))) == 21
    d_squared = Fraction(7, 12)
    assert 4*3*d_squared == 7
    # Hexagon diameter sqrt(7)/3 < 9/10; like-center separation 7/sqrt(12)>2.
    assert 4*d_squared/3 < Fraction(9, 10)**2
    assert 7*d_squared > 4
    print("unit directions cover all six differences; seven-color palette group order 21")


def finite_plane_witness():
    """All coordinates are (x+y*omega)/6; A,B rotate at 0,(5+omega)/6."""
    units = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]
    def add(u, v):
        return (u[0] + v[0], u[1] + v[1])
    def scale(c, u):
        return (c*u[0], c*u[1])
    def rot(u):
        return (-u[1], u[0] - u[1])
    def norm(u):
        return u[0]**2 - u[0]*u[1] + u[1]**2
    def rule(v, letter):
        if letter == "A":
            return rot(v)
        if letter == "a":
            return rot(rot(v))
        if letter == "B":
            return add(rot(v), (6, -3))
        assert letter == "b"
        return rot(rot(add(v, (-6, 3))))

    vertices = set()
    def path(point, word):
        vertices.add(point)
        for letter in word:
            point = rule(point, letter)
            vertices.add(point)
        return point

    # The generators and their product have a fixed point and a unit orbit.
    for center, word in [((0, 0), "A"), ((5, 1), "B"), ((4, 5), "BA")]:
        assert path(center, word) == center
        seed = add(center, (4, 2))
        orbit = [seed, path(seed, word)]
        orbit.append(path(orbit[1], word))
        assert path(orbit[2], word) == seed
        assert all(norm(add(u, scale(-1, v))) == 36
                   for u, v in combinations(orbit, 2))

    # Translation words for the six shortest norm-seven periods.
    periods = {(0, 0): ""}
    for before, after in [("", ""), ("a", "A"), ("A", "a")]:
        for middle in ("aBaB", "bAbA"):
            word = before + middle + after
            p = (0, 0)
            for letter in word:
                p = rule(p, letter)
            assert norm(p) == 36*7
            periods[p] = word
    assert len(periods) == 7

    flower = [(0, 0)] + [scale(6, u) for u in units]
    for x, y in combinations(flower, 2):
        choices = [add(x, scale(6, u)) for u in units
                   if add(add(x, scale(6, u)), scale(-1, y)) in periods]
        assert len(choices) == 1
        z = choices[0]
        assert path(y, periods[add(z, scale(-1, y))]) == z
        vertices.add(x)
    # The ordinary induced unit graph splits by cosets of the triangular lattice.
    edges = []
    def color(point):
        return (point[0]//6 + point[1]//6) % 3
    for u, v in combinations(vertices, 2):
        delta = add(u, scale(-1, v))
        if norm(delta) == 36:
            edges.append((u, v))
            assert delta in [scale(6, w) for w in units]
            assert color(u) != color(v)
    print(f"Finite rotation constraints: {len(vertices)} points, {len(edges)} unit edges, "
          f"{len(set(color(v) for v in vertices))} ordinary colors")


    # Complete every generator step within the original patch to its triangle.
    completed = set(vertices)
    for x in vertices:
        for letter in "AB":
            y = rule(x, letter)
            if y in vertices:
                completed.add(rule(y, letter))
    completed_edges = [(u, v) for u, v in combinations(completed, 2)
                       if norm(add(u, scale(-1, v))) == 36]
    assert all(color(u) != color(v) for u, v in completed_edges)
    assert len(completed) == 58 and len(completed_edges) == 88
    print(f"Local generator certificate: {len(completed)} points, "
          f"{len(completed_edges)} unit edges, 3 ordinary colors")
    return completed, completed_edges


def seven_color_images():
    identity = tuple(range(7))
    cycles = [g for g in permutations(identity)
              if g != identity and power(g, 3) == identity]
    assert len(cycles) == 350
    one = cycle(7, (0, 1, 2))
    two = compose(one, cycle(7, (3, 4, 5)))
    expected = [{(3, 9, (1, 3, 3)): 24, (12, 36, (3, 4)): 24},
                {(1, 3, (1, 3, 3)): 1, (3, 9, (1, 3, 3)): 6,
                 (4, 12, (1, 6)): 9, (4, 12, (3, 4)): 6,
                 (7, 21, (7,)): 36, (12, 36, (3, 4)): 12}]
    for a, reference in zip((one, two), expected):
        result = Counter()
        inverse = power(a, 2)
        for b in cycles:
            t = compose(b, inverse)
            v = compose(a, compose(t, inverse))
            w = compose(a, compose(v, inverse))
            if compose(t, v) != compose(v, t) or compose(t, compose(v, w)) != identity:
                continue
            translations = generated((t, v), identity)
            # The second rotation coset consists of inverses of the first.
            rotations = [compose(h, a) for h in translations]
            if any(g == identity or all(i != x for i, x in enumerate(g)) for g in rotations):
                continue
            if all(compose(h, h) == identity for h in translations):
                # A rainbow flower about every rotation center forces a 1+3+3 action.
                if any(sum(i != x for i, x in enumerate(g)) != 6 for g in rotations):
                    continue
            group = generated((a, b), identity)
            orbits = {frozenset(g[i] for g in group) for i in identity}
            sizes = tuple(sorted(map(len, orbits)))
            result[len(translations), len(group), sizes] += 1
        assert result == reference
        print("seven-color candidates by (translation order, group order, orbit sizes):",
              dict(sorted(result.items())))


def six_denominator_colorings():
    # Residues of x+y*omega modulo 18*(2-omega); basis (126,0),(-36,18).
    def reduce(x, y):
        k, y = divmod(y, 18)
        return (x+36*k) % 126, y

    # Colors on the lexicographically first member of each successive G-orbit.
    three = cycle(7, (0, 1, 2))
    other_three = cycle(7, (3, 4, 5))
    pair = compose(cycle(7, (0, 1)), cycle(7, (2, 3)))
    mixed = compose(pair, cycle(7, (4, 5, 6)))
    certificates = [
        (compose(three, other_three), tuple(range(7)),
         [6,0,0,0,1,1,2,2,3,3,3,4,4,5,5,6,0,3,6,6,0,3,6]),
        (compose(three, cycle(7, (4, 5, 6))), pair,
         [3,0,0,0,0,0,2,2,4,2,2,4,4,5,5,4,0,4,5,0,0,4,2]),
        ((3,0,4,1,5,2,6), (0,4,3,2,1,5,6),
         [6,0,0,0,1,1,1,1,1,2,2,2,2,5,5,6,0,3,6,6,0,2,6]),
        (other_three, three,
         [0,0,0,0,0,0,1,1,3,1,1,5,4,3,3,3,0,3,3,6,0,3,6]),
        (three, mixed,
         [3,0,0,0,0,0,2,2,4,2,2,4,4,4,4,4,4,1,5,0,4,0,2]),
    ]
    for a, t, starts in certificates:
        remaining = {(x, y) for x in range(126) for y in range(18)}
        colors = {}
        for count, initial in enumerate(starts, 1):
            root = min(remaining)
            remaining.remove(root)
            colors[root] = initial
            todo = [root]
            while todo:
                u, v = todo.pop()
                c = colors[u, v]
                for z, expected in ((reduce(-v, u-v), a[c]), (reduce(u+6, v-3), t[c])):
                    if z in colors:
                        assert colors[z] == expected
                    else:
                        remaining.remove(z)
                        colors[z] = expected
                        todo.append(z)
        assert not remaining and set(colors.values()) == set(range(7))
        # Norm 36 forces one of the six listed displacements:
        # 4*36=(2x-y)^2+3y^2, so |y|<=6, and likewise |x|<=6.
        displacements = [(x,y) for x in range(-6,7) for y in range(-6,7)
                         if x*x-x*y+y*y == 36]
        assert sorted(displacements) == sorted([(6,0),(-6,0),(0,6),(0,-6),(6,6),(-6,-6)])
        assert all(color != colors[reduce(x+dx, y+dy)] for (x,y), color in colors.items()
                   for dx,dy in displacements)
        order = len(generated((a,t),tuple(range(7))))
        print(f"Equivariant sixth-Eisenstein mesh: image order={order}, "
              f"{count} orbits, {len(colors)} sites, {3*len(colors)} edge checks")


if __name__ == "__main__":
    assert palette_test(3, 6) == {1: 1, 4: 9}
    assert palette_test(5, 10) == {1: 1}
    assert palette_test(7, 8) == {1: 1, 8: 14}
    metric_and_quotient()
    finite_plane_witness()
    seven_color_images()
    six_denominator_colorings()
