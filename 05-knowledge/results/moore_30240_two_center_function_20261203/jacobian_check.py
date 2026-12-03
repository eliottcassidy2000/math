"""Exact finite controls for the route Jacobians and the polynomial extension."""

from collections import Counter
from itertools import permutations
from math import comb

import sympy as sp


def check_route_coranks():
    for q in (2, 6, 56):
        # All ordered row pairs and all starting symbols. Translation invariance
        # leaves just one matrix rank to check in each dimension.
        for i in range(q):
            for j in range(q):
                if i == j:
                    continue
                collisions = 0
                for a in range(q):
                    route = [
                        a if k == j else (((a + k - i) % q) + j - k) % q
                        for k in range(q)
                    ]
                    counts = Counter(route)
                    assert len(counts) == 2
                    assert set(counts) == {a, (a + j - i) % q}
                    collisions += sum(comb(n, 2) for n in counts.values())
                    if (i, j, a) == (0, 1, 0):
                        full = sp.zeros(q)
                        for k, dest in enumerate(route):
                            full[dest, k] = 1
                        # Coordinates on U use e_k-e_last as the basis.
                        tangent = full[:-1, :-1] - full[:-1, -1] * sp.ones(1, q - 1)
                        assert q - 1 - tangent.rank() == q - 2
                assert collisions == q * comb(q - 1, 2)
        print(f"q={q}: route corank {q - 2}, collision pairs per row pair {collisions}")


def check_keller_extension():
    x, y, z, t = sp.symbols("x y z t")
    point = sp.Matrix([x, y, z])
    u = 1 + x * y
    normalized = sp.Matrix([
        (2 * x - 3 * x**2 * y - x**3 * z) / 2,
        y + 3 * x * u**2 * z + 3 * x * y**2 * (4 + 3 * x * y),
        u**3 * z + y**2 * u * (4 + 3 * x * y),
    ])
    derivative = normalized.jacobian(point)
    assert sp.expand(derivative.det()) == 1
    assert derivative.subs({x: 0, y: 0, z: 0}) == sp.eye(3)
    quarter = sp.Rational(1, 4)
    preimages = [(0, 0, -quarter), (1, -6 * quarter, 26 * quarter)]
    common_image = sp.Matrix([0, 0, -quarter])
    for m in (1, 2, 4):
        scale = {v: t**m * v for v in point}
        lifted = normalized.subs(scale).applyfunc(lambda v: sp.expand(v / t**m))
        differences = [sp.Poly(v, t) for v in lifted - point]
        order = min(j for f in differences for (j,), coeff in f.terms() if coeff != 0)
        assert order == m
        assert max(sp.Poly(v, t, x, y, z).total_degree() for v in lifted) == 7 + 6 * m
        # The tangent Jacobian is DC evaluated at the scaled point.
        assert (lifted.jacobian(point) - derivative.subs(scale)).applyfunc(sp.expand).is_zero_matrix
        for a in preimages:
            assert lifted.subs(dict(zip(point, a))).subs(t, 1) == common_image
    print("Unit Jacobian and collision verified; first transverse difference at order 1, 2, 4.")


def check_signed_lifts():
    # Test the full affine composition law at dimension four, the lowest
    # dimension of the hyperplane construction.
    q = 4
    ones = sp.ones(q, 1)
    b = ones / q
    matrices = {}
    for p in permutations(range(q)):
        perm = sp.eye(q)[:, list(p)]
        sign = perm.det()
        linear = perm + (sign - 1) * b * ones.T
        shift = (1 - sign) * b
        matrix = linear.row_join(shift).col_join(sp.Matrix([[0] * q + [1]]))
        assert linear.det() == 1
        for a in range(q):
            assert linear[:, a] + shift == sp.eye(q)[:, p[a]]
        matrices[p] = matrix
    for p, lp in matrices.items():
        for s, ls in matrices.items():
            assert lp * ls == matrices[tuple(p[a] for a in s)]
    print("All 24 signed affine lifts and their 576 products verified at q=4.")


if __name__ == "__main__":
    check_route_coranks()
    check_keller_extension()
    check_signed_lifts()
