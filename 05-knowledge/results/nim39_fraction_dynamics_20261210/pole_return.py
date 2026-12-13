"""Exact checks for the ternary pole return and primitive dyadic zero shells."""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def odd_part(n):
    return n // (n & -n)


def verify_return():
    for b in range(3, 66, 2):
        seen = {}
        collisions = []
        for j in range(1, 81):
            component = odd_part(b**j - 1)
            if component in seen:
                collisions.append((seen[component], j))
            seen[component] = j
        expected = [(1, 2)] if odd_part(b+1) == 1 else []
        assert collisions == expected
    ternary = {1+2*3**j for j in range(81)}
    dyadic = {3, *(3+2**k for k in range(1, 133))}
    assert ternary & dyadic == {3, 7, 19}


def ternary_sign(j, signs):
    level = 0
    while j % 3 == 0:
        j //= 3
        level += 1
    return signs[level] if j % 3 == 1 else -signs[level]


def gap_displacement(n, roots, signs):
    values = [ternary_sign(i, signs) for i in range(1, n//2+1)]
    gaps = [i for i in range(1, len(values)) if values[i-1] != values[i]]
    assert len(roots) == len(gaps)
    # Roots and gaps are sorted along the positive semicircle.
    return max(max(Fraction(i, n)-r, r-Fraction(i+1, n), 0)
               for i, r in zip(gaps, roots))


def verify_roots():
    for levels in range(1, 8):
        n = 3**levels
        for signs in product((1, -1), repeat=levels):
            pattern = [ternary_sign(i, signs) for i in range(1, n//2+1)]
            changes = sum(a != b for a, b in zip(pattern, pattern[1:]))
            assert 3+2*changes == 1+2*3**(levels-1)
    for levels, k, expected in [(2, 2, 0), (3, 4, Fraction(5, 288))]:
        n = 3**levels
        roots = [Fraction(i, 2**(k+1)) for i in range(1, 2**k, 2)]
        shifts = [gap_displacement(n, roots, signs)
                  for signs in product((1, -1), repeat=levels)]
        assert min(shifts) == expected
        print(f"At order {n}, least possible maximum shift of a positive dyadic root: {expected}")


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def predecessors(b):
    result = set()
    for h in range(1, (b-1)//2+1, 2):
        if ((b-1)//2) % h:
            continue
        r = 2*(b-1)//h - 1
        allowed_child = all(p % 4 == 3 for p in range(2, h+1) if h % p == 0 and prime(p))
        if allowed_child and prime(r) and r % 4 == 3:
            result.add(r*h)
    return result


def verify_abscissae():
    for p in range(3, 256, 4):
        if not prime(p):
            continue
        residues = {x*x % p for x in range(1, p)}
        xs = {x for x in range(p) if (x**3-x) % p in residues | {0}}
        twist = {-x % p for x in xs}
        assert xs | twist == set(range(p))
        assert xs & twist == {0, 1, p-1}
        assert len(xs) == (p+3)//2
        if p == 19:
            assert sorted(sum((y-x) % p in residues for y in xs) for x in xs) == [4]*4+[5]*3+[6]*4
    for p, target in [(19, 11), (11, 7), (7, 5), (3, 3)]:
        jumps = {x*x % p for x in range(1, p)}
        price = sum((v-1) % p in jumps and -v % p in jumps for v in range(p))
        assert 2*price+1 == target
    sources = {5: {7}, 7: {9, 11}, 11: {19}, 19: {27, 33}, 9: set(),
               27: set(), 33: set(), 3: {3}}
    for b, expected in sources.items():
        assert predecessors(b) == expected
    triples = [(35, b, isqrt(35**2+b*b)) for b in range(1, 613)
               if gcd(35, b) == 1 and isqrt(35**2+b*b)**2 == 35**2+b*b]
    assert triples == [(35, 12, 37), (35, 612, 613)]


if __name__ == "__main__":
    verify_return()
    verify_roots()
    verify_abscissae()
    print("Odd-part collisions, ternary poles, finite-field folds and 35's two triples checked.")
