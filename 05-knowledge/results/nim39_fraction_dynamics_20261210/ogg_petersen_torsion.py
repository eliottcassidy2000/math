"""Exact permutations and finite fibers for OGG-PETERSEN-TORSION.md (SymPy)."""

from collections import Counter
from itertools import permutations, product
from sympy import Poly, symbols


def compose(g, h):
    return tuple(g[x] for x in h)


def conjugate(g, h):
    return compose(compose(g, h), tuple(g.index(x) for x in range(len(g))))


def alt(n):
    return [g for g in permutations(range(n))
            if sum(a > b for i, a in enumerate(g) for b in g[i+1:]) % 2 == 0]


def cycle_type(forward):
    todo = set(forward)
    hist = Counter()
    while todo:
        x = next(iter(todo))
        length = 0
        while x in todo:
            todo.remove(x)
            x = forward[x]
            length += 1
        hist[length] += 1
    return dict(sorted(hist.items()))


def card_and_diagonal_checks():
    A, G = alt(4), alt(5)
    invol = (1, 0, 3, 2)
    first_rot = (1, 2, 0, 3)
    S, R = invol+(4,), (2, 1, 4, 3, 0)
    core = tuple(range(4))
    V = [a for a in A if compose(a, a) == core]
    edges = {conjugate(g, S) for g in G}
    first = conjugate(first_rot+(4,), S)
    rotor = {conjugate(g, S): conjugate(g, first) for g in G}
    assert len(edges) == 15 and cycle_type(rotor) == {3: 5}
    assert all(rotor[conjugate(g, e)] == conjugate(g, rotor[e]) for g, e in product(G, edges))
    for rotations in (1, 2):
        switch = {e: conjugate(S, e) for e in edges}
        third = {e: conjugate(R, rotor[e] if rotations == 1 else rotor[rotor[e]]) for e in edges}
        cusp = {e: switch[third[e]] for e in edges}
        assert [cycle_type(g) for g in (switch, third, cusp)] == [
            {1: 3, 2: 6}, {1: 3, 3: 4}, {15: 1}]
    print('Petersen cards: both signs have one 15-cycle and five commuting triples')

    for subgroup, expected in ((A, (60, 4, 3, 4, 2)), (V, (180, 12, 0, 12, 7))):
        todo = set(product(A, G))
        label = {}
        reps = []
        while todo:
            a, g = next(iter(todo))
            rep_id = len(reps)
            reps.append((a, g))
            for h in subgroup:
                elt = compose(a, h), compose(g, h+(4,))
                label[elt] = rep_id
                todo.remove(elt)
        maps = []
        for b, k in [(invol, S), (first_rot, R)]:
            maps.append({i: label[compose(b, a), compose(k, g)] for i, (a, g) in enumerate(reps)})
        turn, third = maps
        cusp = cycle_type({i: turn[third[i]] for i in range(len(reps))})
        assert len(cusp) == 1 and 15 in cusp
        e2, e3, c = cycle_type(turn).get(1, 0), cycle_type(third).get(1, 0), cusp[15]
        genus = 1+(len(reps)-3*e2-4*e3-6*c)//12
        result = (len(reps), e2, e3, c, genus)
        assert result == expected
        print('Degree, elliptic fixed points, cusps, genus:', result)


def isogeny_checks():
    # Checking identities on each universal affine coordinate avoids sampling points.
    x = symbols('x')
    for B, scale in ((20, 1), (-540, 3)):
        next_B = -27*B // scale**6
        X = (x**3 + 4*B)/(x**2*scale**2)
        y_multiplier = (x**3-8*B)/(x**3*scale**3)
        assert ((x**3+B)*y_multiplier**2 - X**3 - next_B).cancel() == 0
    U, V = symbols('U V')
    M = U**2 + U*V + V**2
    x, y = 4*M/3, 4*M*(U+V)/3
    # k²=-135/4 gives source B=20, or intrinsically B=−16k²/27.
    B = -16*(U**3-V**3)**2/27
    assert (y**2 - x**3 - B).expand() == 0
    assert ((x**3 + 4*B)/x**2 - 4*U*V).cancel() == 0
    assert (y*(x**3-8*B)/x**3 - 4*(U**3+V**3)).cancel() == 0
    print('Fermat cubic quotient, forward and reverse rational 3-isogenies passed')


def arithmetic_checks():
    ogg = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 47, 59, 71)
    split = [p for p in ogg if p > 5 and pow(-15, (p-1)//2, p) == 1]
    assert split == [17, 19, 23, 31, 47]
    assert [p for p in split if p % 5 in (1, 4)] == [19, 31]
    x = symbols('x')
    assert (x**3 * (2*x**2-5*x+20) + 108 - (2*x+3)*(x**2-2*x+6)**2).expand() == 0
    for p, a, b, tr in [(19, 5, 1, 4), (31, 3, 8, 2)]:
        pts = 1+sum((y*y-z**3-a*z-b) % p == 0 for y, z in product(range(p), repeat=2))
        assert pts == p+1-tr and (1728*4*a**3-5*(4*a**3+27*b*b)) % p == 0
        delta = tr*tr-4*p
        assert all(delta % ell == 0 and delta % ell**2 != 0 for ell in (3, 5))
        roots = [r for r in range(p) if (2*r*r-5*r+20) % p == 0]
        assert len(roots) == 2
        for r in roots:
            t = r + x**3
            fiber = Poly(-16*t**3*(2*t*t-5*t+20)-5, x, modulus=p)
            assert fiber.degree() == 15 and fiber.is_irreducible
        print(f'p={p}: {pts} elliptic points; both degree-15 fibers at j=5 are irreducible')


if __name__ == '__main__':
    card_and_diagonal_checks()
    arithmetic_checks()
    isogeny_checks()
