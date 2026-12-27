"""Run python3 -B check_squares.py with assertions enabled. No external packages."""
from collections import Counter
from math import prod, isqrt, factorial
from fractions import Fraction


def primes(limit):
    keep = bytearray(b"\x01") * (limit + 1)
    for p in range(2, isqrt(limit)+1):
        if keep[p]:
            keep[p*p::p] = bytes((limit-p*p)//p + 1)
    return [p for p in range(2, limit+1) if keep[p]]


def small_checks():
    C = (1,8,28,21,4,32,17,19,30,6,3,13,12,24,25,11,
         5,31,18,7,29,20,16,9,27,22,14,2,23,26,10,15)
    D = C[:17] + tuple(reversed(C[17:22])) + (33,) + C[22:]
    match = {(4*j,4*(9-j)) for j in range(1,5)}
    for cycle in [C,D]:
        assert sorted(cycle) == list(range(1,len(cycle)+1))
        edges = {tuple(sorted(x)) for x in zip(cycle, cycle[1:]+cycle[:1])}
        assert all(isqrt(a+b)**2 == a+b for a,b in edges)
        assert match - edges == (set() if cycle == C else {(16,20)})
    print("matching losses at 32 and 33", [], [(16,20)])
    bad = []
    for n in range(2,31):
        y = n*n
        for p in primes(y+2*n):
            if p > y+1 and (y+1)*(2+(2*n-1)*y)//2 % p == 0:
                bad.append((n,p))
    assert bad == [(2,7),(4,19)]
    print("extra polygon primes through n=30", bad)


def initial():
    ps = primes(65537)
    for n in range(1,65536):
        for candidate in range(n*n+1,n*n+2*n+1):
            for p in ps:
                if p > n or candidate % p == 0:
                    break
            if p > n:
                break
        else:
            raise AssertionError(n)
    print("prime by trial division, 1 <= n <= 65535")


def segment(n):
    x = n*n+2*n
    values = list(range(n*n+1, x+1))
    vals = Counter()
    for p in primes(2*n):
        for k in range(-(n*n+1)%p, 2*n, p):
            while values[k] % p == 0:
                vals[p] += 1
                values[k] //= p
        h = 2*n
        while h:
            h //= p
            vals[p] -= h
    vals.update(x for x in values if x>1)
    assert all(v>=0 for v in vals.values())
    return +vals


def trace(n):
    y, x = n*n, n*n+2*n
    d = 4
    while factorial(d)**4 < 32*d*d*n*(x-1).bit_length():
        d += 2
    assert n >= 1024*d*d
    terms = [(j**4,(x if j%2 == 0 else y)**4) for j in range(2,d+1)]
    den = [k*x**4-c for k,c in terms]
    Z = prod(den)
    A = sum(k*(Z//t) for (k,_),t in zip(terms,den))
    # Ascending integer coefficients in p^4.
    coeff = [1]
    for k,c in terms + [(-A,-Z-A*x**4)]:
        seq = [0]*(len(coeff)+1)
        for i,u in enumerate(coeff):
            seq[i] -= c*u
            seq[i+1] += k*u
        coeff = seq
    vals = segment(n)
    moments = [sum(v*p**(4*i) for p,v in vals.items()) for i in range(d+1)]
    tr = sum(a*b for a,b in zip(coeff,moments))
    count = sum(y < p <= x for p in vals)
    assert count == -(-tr//(Z*Z))
    gap = Fraction(count) - Fraction(tr,Z*Z)
    assert 0 <= gap < Fraction(3,10)
    print(n, "quartic degree", d, "primes", count, "error times 10^6 rounded up", -((-10**6*gap)//1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    small_checks()
    initial()
    for base in [65536, 99991, 250000]:
        trace(base)
