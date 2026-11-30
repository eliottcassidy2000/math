"""Replay the Kummer pencil, modular pairing and stress period calculations."""
from functools import lru_cache
from itertools import product

import sympy as sp


PRIME = 5
# Homogeneous binary form, coefficient i attached to T^i Z^(degree-i).
FACTORS = ((1, 0, 0, 0, 1), (1, 0, 6, 0, 1), (-1, 2, 1), (-1, -2, 1))
# The projective fibers are Q, P, P-6Q, P+6Q.
FIBERS = ((0, 1), (1, 0), (1, -6), (1, 6))


def multiply(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return tuple(x % PRIME for x in result)


def normalized(coefficients):
    first = next((x % PRIME for x in coefficients if x % PRIME), 0)
    if not first:
        return ()
    scale = pow(first, -1, PRIME)
    return tuple(x * scale % PRIME for x in coefficients)


def projective_forms(degree):
    for first in range(degree + 1):
        for tail in product(range(PRIME), repeat=degree - first):
            yield (0,) * first + (1,) + tail


@lru_cache(None)
def fiber_forms(degree, odd_part):
    free_degree = (degree - len(odd_part) + 1) // 2
    return {normalized(multiply(odd_part, multiply(s, s))) for s in projective_forms(free_degree)}


def coprime(left, right):
    if left[-1] == right[-1] == 0:  # Shared root at infinity.
        return False

    def trim(coefficients):
        while coefficients and coefficients[-1] == 0:
            coefficients.pop()
        return coefficients

    a, b = trim(list(left)), trim(list(right))
    while b:
        leading_inverse = pow(b[-1], -1, PRIME)
        while len(a) >= len(b):
            shift, scale = len(a) - len(b), a[-1] * leading_inverse
            for i, x in enumerate(b):
                a[shift + i] = (a[shift + i] - scale * x) % PRIME
            trim(a)
        a, b = b, a
    return len(a) == 1


def pencils_at(degree, collision, factors=FACTORS):
    pencils = set()
    for allocation in product(range(4), repeat=len(factors)):
        parts = [(1,)] * 4
        for factor, index in zip(factors, allocation):
            parts[index] = multiply(parts[index], factor)
        parts[0] = multiply(parts[0], multiply(collision, collision))
        if max(map(len, parts)) > degree + 1:
            continue
        sets = [fiber_forms(degree, h) for h in parts]
        i, j, k, l = sorted(range(4), key=lambda index: len(sets[index]))
        a, b = FIBERS[i]
        c, d = FIBERS[j]
        inverse = pow((a * d - b * c) % PRIME, -1, PRIME)

        def coordinates(index):
            e, f = FIBERS[index]
            return (e * d - f * c) * inverse % PRIME, (a * f - b * e) * inverse % PRIME

        coordinates_by_index = [coordinates(index) for index in range(4)]
        for first in sets[i]:
            for second in sets[j]:
                if not coprime(first, second):
                    continue
                for scale in range(1, PRIME):
                    def form(index):
                        u, v = coordinates_by_index[index]
                        return tuple((u * x + v * scale * y) % PRIME for x, y in zip(first, second))

                    if normalized(form(k)) in sets[k] and normalized(form(l)) in sets[l]:
                        pencils.add((allocation, normalized(form(1) + form(0))))
    return pencils


def check_pencils():
    t = sp.symbols("t")
    seed = (t**4 + 1) * (t**4 + 6*t**2 + 1) * (t**4 - 6*t**2 + 1)
    factors = [sum(x*t**i for i, x in enumerate(h)) for h in FACTORS]
    assert sp.expand(sp.prod(factors) - seed) == 0
    assert all(sp.Poly(h, t).is_irreducible for h in factors)
    assert all(seed.subs(t, x) % PRIME != 0 for x in range(PRIME))
    collision_forms = [(-r % PRIME, 1) for r in range(PRIME)] + [(1, 0)]
    for degree, expected in [(6, 0), (8, 14)]:
        results = [pencils_at(degree, form) for form in collision_forms]
        counts = [len({pencil for _, pencil in pairs}) for pairs in results]
        assert counts == [expected] * 6, counts
        print(f"Degree {degree}, collision 0,1,2,3,4,infinity: {counts}")
        if degree == 8:
            allocations = {a for pairs in results for a, _ in pairs}
            assert len(allocations) == 33
            assert all(a[2] == a[3] and len(set(a) | {0}) < 4 for a in allocations)
            print("33 allocations left; both real quadratic orbits always map to the same fiber.")
    # Dropping rational Galois grouping gives spurious degree-six pencils.
    local_factors = ((2, 0, 1), (3, 0, 1), (1, 1, 1), (4, 2, 1), (4, 3, 1), (1, 4, 1))
    local_product = sp.prod(sum(x*t**i for i, x in enumerate(h)) for h in local_factors)
    assert sp.Poly(seed-local_product, t, modulus=5).is_zero
    counts = [len({p for _, p in pencils_at(6, h, local_factors)}) for h in collision_forms]
    assert counts == [16] * 6
    print("Degree six after forgetting the rational orbit partition:", counts)
    a, b = 1+t**4+t**8, t**2+t**6
    square = (t*(t**4-1)**2)**2
    assert sp.Poly(a*b*(a-6*b)*(a+6*b) - seed*square, t, modulus=5).is_zero
    print("Explicit degree-eight local control verified.")


def check_modular_and_stress():
    # Nonbacktracking cyclic correspondences on the 3-regular isogeny tree.
    eigenvalue = -2
    cyclic = [1, eigenvalue, eigenvalue**2-3, eigenvalue**3-5*eigenvalue]
    entries = [12*cyclic[0], 4*cyclic[1], 2*cyclic[2], cyclic[3]]
    gram = sp.Matrix(4, 4, lambda i, j: entries[abs(i-j)])
    old = gram[:3, :3]
    assert (old.det(), gram.det()) == (400, 2000)
    residual = sp.Matrix([0, sp.Rational(1, 2), 1, 1])
    assert gram*residual == sp.Matrix([0, 0, 0, 5])
    print("Level 88 Gram row:", entries, "Old and full determinants:", old.det(), gram.det())
    z = sp.symbols("z")
    h = z**2/(1-z**2)**4
    for pole in [1, -1]:
        residues = [sp.residue(z**k*h, z, pole) for k in range(3)]
        assert residues == [sp.Rational(pole, 32), 0, -sp.Rational(pole, 32)]
    print("Stress residue triples verified.")


if __name__ == "__main__":
    check_pencils()
    check_modular_and_stress()
