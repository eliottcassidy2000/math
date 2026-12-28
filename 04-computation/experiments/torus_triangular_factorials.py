"""Exact arithmetic accompanying torus-triangular-factorials.md. No dependencies."""
from itertools import product
from math import isqrt, prod

LIMIT = 1_000_000


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def square(z):
    return isqrt(z) ** 2 == z


def small():
    primes = []
    P = F = 1
    sq_tri, sq_bro, baker_tri, baker_bro = [], [], [], []
    tri, bro = [], []
    general_sq, general_baker = [], []
    for n in range(1, 768):
        F *= n
        if prime(n):
            primes.append(n)
            P *= n
        if square(8 * F + 1):
            tri.append(n)
        if square(F + 1):
            bro.append(n)
        if F < P ** 4:
            general_sq.append(n)
        if F ** 2 < P ** 7:
            general_baker.append(n)
        if 2 * F < P ** 4:
            sq_tri.append(n)
        if F < 4 * P ** 4:
            sq_bro.append(n)
        if (2 * F) ** 2 < P ** 7:
            baker_tri.append(n)
        if F ** 2 < 16 * P ** 7:
            baker_bro.append(n)
    assert tri == [1, 3, 5] and bro == [4, 5, 7]
    last = [max(s) for s in (sq_tri, sq_bro, baker_tri, baker_bro)]
    assert last == [113, 114, 48, 49]
    assert [max(general_sq), max(general_baker)] == [113, 48]
    print("Integer square roots through 767. Triangular", tri, "Brocard", bro)
    print("Last open indices for exponent 2 then 7/4, in pairs", last)


def sieve():
    # A nonsquare at one prime excludes an integer square. All moduli exceed LIMIT.
    # Keep 1..7 as positive as well as negative controls for both predicates.
    tri = bytearray([1]) * (LIMIT + 1)
    bro = bytearray(tri)
    tri[0] = bro[0] = 0
    p = LIMIT
    used = []
    while True:
        p += 1
        if not prime(p):
            continue
        used.append(p)
        residues = bytearray(p)
        for x in range((p + 1) // 2):
            residues[(x * x) % p] = 1
        assert residues.count(1) == (p + 1) // 2
        f = 1
        for n in range(1, LIMIT + 1):
            f = (f * n) % p
            if tri[n] and not residues[(8 * f + 1) % p]:
                tri[n] = 0
            if bro[n] and not residues[(f + 1) % p]:
                bro[n] = 0
        if tri.count(1) == bro.count(1) == 3:
            break
        if len(used) == 64:
            raise ArithmeticError("inconclusive sieve")
    t = [i for i, flag in enumerate(tri) if flag]
    b = [i for i, flag in enumerate(bro) if flag]
    assert t == [1, 3, 5] and b == [4, 5, 7]
    print("Modular tests through", LIMIT, "using the next", len(used), "primes through", used[-1])
    print("Survivors. Triangular", t, "Brocard", b)


def support():
    # Upper bounds on p^(2/(p-1)), rounded UP in units of 10^-6.
    primes = [p for p in range(2, 1034) if prime(p)]
    assert len(primes) == 174
    num, den = 272, 100
    step = 10**6
    for p in primes:
        lo, hi = step, 4 * step
        goal = p**2 * step ** (p - 1)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid ** (p - 1) >= goal:
                hi = mid
            else:
                lo = mid
        assert hi ** (p - 1) >= goal
        num, den = num * hi, den * step
    upper = (num + den - 1) // den
    assert upper < LIMIT
    print("Upper bound on e times product for 174 primes", upper)


def extended_support():
    # Replay alongside moore57_local_20261227/triangular.cpp (N = 2**25).
    # Integer bounds throughout, in units 1/(d*unit) of a base-2 log.
    d, unit = 2**14, 2**38
    upper = (272**d // 100**d).bit_length()*unit
    ps = [p for p in range(2, 6164) if prime(p)]
    assert len(ps) == 803 and ps[-1] == 6163
    for p in ps:
        upper += (2*unit*(p**d).bit_length()+p-2)//(p-1)
    assert upper*10000 < 249996*d*unit
    assert upper < 25*d*unit
    print("803-prime log2 upper bound in units 2^-52", upper, "<", 25*d*unit)


def weighted_cutoff():
    # Rigorously bound 16 log2(p) above for primes, 16 log2(n!) below.
    weights = (0, 736, 472, 400, 328, 270, 230, 199, 173, 154, 138)
    flag = bytearray([1]) * (LIMIT + 1)
    flag[:2] = bytearray(2)
    for p in range(2, isqrt(LIMIT) + 1):
        if flag[p]:
            flag[p*p::p] = bytearray((LIMIT - p*p) // p + 1)
    theta = [0]
    lower = 0
    last = 0
    for n in range(1, LIMIT + 1):
        b = (n**16).bit_length()
        theta.append(theta[-1] + b * flag[n])
        lower += 69 * (b - 1)
        upper = 736 * theta[n] - sum(
            (weights[j-1] - weights[j]) * theta[n//j] for j in range(2, 11))
        if lower <= upper + 30000 * 16:
            last = n
    assert last == 6428
    print("Last index still open under the weighted comparison", last)
    return last


def divisor_family(stop):
    factors = [(2, 6), (3, 4), (5, 2), (7, 2), (11, 1), (13, 1), (17, 1), (19, 1)]
    divs = sorted(prod(row) for row in product(
        *[[p**k for k in range(a+1)] for p, a in factors]))
    assert divs[-1] == 293318625600 and len(set(divs)) == len(divs) == 5040
    controls = []
    p = stop
    while len(controls) < 32:
        p += 1
        if prime(p):
            sq = bytearray(p)
            for j in range((p + 1) // 2):
                sq[j*j % p] = 1
            controls.append((p, sq))
    sols = []
    F = 1
    for n in range(1, stop+1):
        F *= n
        rem = divs
        for p, sq in controls:
            c = (4 * F) % p
            rem = [d for d in rem if sq[(1 + c*d) % p]]
            if not rem:
                break
        hits = []
        for d in rem:
            r = isqrt(1 + 4*d*F)
            if r*r == 1 + 4*d*F:
                hits.append((n, d, (r-1)//2))
        if n <= 113:
            assert [d for _, d, _ in hits] == [d for d in divs if square(1 + 4*d*F)]
        sols.extend(hits)
    counts = [sum(i == n for i, _, _ in sols) for n in range(1, 9)]
    assert counts == [93, 95, 79, 33, 25, 6, 4, 2] and sum(counts) == len(sols)
    assert sols[-2:] == [(8, 416, 4095), (8, 678300, 165375)]
    print("Solutions by n for the 5040 divisors through n =", stop, counts)
    print("Total", len(sols), "last two", sols[-2:])


if __name__ == "__main__":
    small()
    support()
    extended_support()
    sieve()
    divisor_family(weighted_cutoff())
