"""One fixed family of 165 rational C2 × C2 curves realizing the three fork heights."""
from itertools import combinations
from math import isqrt

from fork_modules import cube
from fork_packings import packing_counts

# Coordinate labels remain fixed at every prime, with a square difference giving i -> j.
REDUCTIONS = {
    103: (0, (0, 1, 14, 2, 30, 9, 64, 27, 16, 36, 49)),
    83: (2, (0, 1, 28, 70, 4, 31, 69, 13, 64, 36, 21)),
    79: (4, (0, 1, 10, 46, 32, 50, 52, 17, 11, 67, 8)),
}


def prime(n):
    return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))


ROOTS = (0, 675372, 684861, 497904, 394005, 464333, 1053754, 341060, 207149, 1008818, 194822)


def valuation_support(d, trial_primes):
    d = abs(d)
    support = set()
    for p in trial_primes:
        if p*p > d:
            break
        while d % p == 0:
            support.symmetric_difference_update({p})
            d //= p
    if d > 1:
        support.add(d)
    return support


def curve_order(a, b, c, p, squares):
    return 1 + sum(1 if y == 0 else 2*int(y in squares)
                   for y in ((x-a)*(x-b)*(x-c) % p for x in range(p)))


def main():
    roots = ROOTS
    primes = [p for p in range(2,isqrt(max(roots))+1) if prime(p)]
    pivots = {}
    for a,b in combinations(roots,2):
        support = valuation_support(a-b,primes)
        while support:
            pivot = max(support)
            if pivot not in pivots:
                pivots[pivot] = support
                break
            support = support ^ pivots[pivot]
    assert len(pivots) == 55
    small = {p:{x*x % p for x in range(1,p)} for p in primes if 5 <= p <= 113}
    witnesses = []
    for a,b,c in combinations(roots,3):
        for p,squares in small.items():
            if len({a%p,b%p,c%p}) < 3:
                continue
            order = curve_order(a,b,c,p,squares)
            if order % 8 == 4 and order % 3:
                witnesses.append(p)
                break
    assert len(witnesses) == 165
    print('pair-difference valuation rank', len(pivots), 'certified torsion groups', len(witnesses),
          'largest prime needed', max(witnesses))
    models = list(cube())
    for p,(corner, reduction) in REDUCTIONS.items():
        assert tuple(x % p for x in roots) == reduction
        squares = {k*k % p for k in range(1,p)}
        rows = tuple(sum(1<<j for j,y in enumerate(roots) if (y-x)%p in squares) for x in roots)
        original = models[corner]
        desired = tuple(r | (0 if 238 & (1<<i) else 1<<10) for i,r in enumerate(original)) + (238,)
        assert rows == desired
        _, counts, _ = packing_counts(rows)
        height = sum((1<<k)*v for k,v in enumerate(counts))
        bits = []
        for triple in [(2,3,6),(2,5,7)]:
            a,b,c = (roots[i] % p for i in triple)
            order = curve_order(a,b,c,p,squares)
            bits.append(int(order % 8 == 4))
        print('prime',p,'corner',corner,'height',height,'two order-four failure bits',bits)


if __name__ == '__main__':
    main()
