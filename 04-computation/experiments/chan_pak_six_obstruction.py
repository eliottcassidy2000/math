"""Six-component classification and exact bounds on all 64 compatibility sums."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import gcd

from chan_pak_adaptive_gap import covers, profile, strong
from chan_pak_small_modules import REPS, labelled, relabel


# (g, f) -> multiplicity of strong types with gcd(g, f) = 1 at order six
SIX = {(17, 224): 2, (19, 256): 2, (23, 272): 2, (23, 296): 2,
       (25, 304): 2, (29, 320): 4, (31, 328): 2, (37, 352): 1,
       (37, 376): 4, (41, 416): 1, (43, 424): 2}
ODD = {3, 5, 7, 11, 13, 17, 19, 37, 41, 47, 53}
CROSS = {5, 11, 17, 19, 37, 41}


def support(n):
    primes = set()
    for r in range(2, n+1):
        if n % r == 0:
            primes.add(r)
            while n % r == 0:
                n //= r
    return primes


def representatives():
    seen = set()
    for a in labelled(6):
        if a in seen or not strong(a):
            continue
        block = {relabel(a, order) for order in permutations(range(6))}
        assert not seen.intersection(block)
        seen.update(block)
        yield a


def upper(g, f, exponent):
    """Rational upper bound on (g/f) ** (exponent/58)."""
    scale = 10**7
    lo, hi = 0, scale
    while lo + 1 < hi:
        mid = (lo + hi)//2
        if mid**58 * f**exponent >= scale**58 * g**exponent:
            hi = mid
        else:
            lo = mid
    return Fraction(hi, scale)


def main():
    total = set()
    mask_count = Counter()
    for n, reps in {**REPS, 6: list(representatives())}.items():
        counts = Counter(profile(a, 0)[:2] for a in reps)
        if n == 6:
            assert sum(counts.values()) == 35
            assert {v: counts[v] for v in counts if gcd(*v) == 1} == SIX
        for (g, f), count in counts.items():
            total.update(support(f) - {2})
            assert 2*g <= f
            if gcd(g, f) == 1:
                assert g**8 < f**5
                mask_count[g, f] += count * 2**n
            else:
                assert gcd(g, f) % 3 == 0 or gcd(g, f) % 13 == 0
    assert total == ODD
    g_primes = set().union(*(support(g) for g, _ in mask_count))
    assert g_primes == {5, 11, 17, 19, 23, 29, 31, 37, 41, 43}
    assert total & g_primes == CROSS

    u, v, _ = covers()
    A, beta = 809*u + 17560*v, 17560*v
    assert {r for r in ODD if A % r == 0} == {17, 53}
    assert beta % (17*53) == 0
    assert {r for r in ODD if 18369*13783 % r == 0} == {3, 7, 11, 13}

    combined = sum(Fraction(m*g, f*f) for (g, f), m in mask_count.items())
    assert combined > 1
    bounds = []
    for size in range(len(CROSS)+1):
        for T in combinations(sorted(CROSS), size):
            val = sum(m*upper(g, f, 48+size)/f
                      for (g, f), m in mask_count.items()
                      if all((g if r in T else f) % r for r in CROSS))
            assert val < Fraction(9992, 10000)
            bounds.append((val, T))
    assert len(bounds) == 64
    worst, where = max(bounds)
    print("Strong types of order six", sum(counts.values()))
    print("Unrestricted types of order six", sum(SIX.values()))
    print("Combined sum at exponent one", float(combined))
    print("Largest upper bound and phase", worst, float(worst), where)


if __name__ == "__main__":
    main()
