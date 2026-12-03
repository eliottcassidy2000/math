"""Exact finite checks for the signed rotation and fourth-difference formulas."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb


def cube_quotient(outer, inner):
    center = max(outer) + 1
    polynomial = Counter()
    for sign, pair in [(1, outer), (-1, inner)]:
        for radius in pair:
            for index in (center-radius, center+radius):
                polynomial[index] += sign
    coeff = [polynomial[i] for i in range(2*center)]
    for _ in range(4):
        partial = 0
        quotient = []
        for value in coeff:
            partial -= value
            quotient.append(partial)
        assert quotient.pop() == 0
        coeff = quotient
    return coeff


def check_shells(bound):
    shells = defaultdict(list)
    for a in range(bound+1):
        for b in range(a, bound+1):
            shells[a*a+b*b].append((a,b))
    tested = 0
    for pairs in shells.values():
        for outer, inner in combinations(pairs, 2):
            a,b = outer
            r,s = inner
            assert a < r <= s < b
            quotient = cube_quotient(outer, inner)
            assert min(quotient) >= 0
            assert 12*sum(quotient) == a**4+b**4-r**4-s**4 > 0
            tested += 1
    return tested


def check_minima():
    small = []
    for b in range(1,14):
        for a in range(b):
            for r in range(a+1,b):
                for s in range(r,b):
                    if a*a+b*b == r*r+s*s:
                        cost = ((r*s)**2-(a*b)**2)//6
                        if cost <= 120:
                            small.append((cost,a,b,r,s))
    assert small == [(24,0,5,3,4), (96,1,7,5,5), (120,1,8,4,7)]
    for modulus in (16,9):
        products = defaultdict(set)
        for x in range(modulus):
            for y in range(modulus):
                products[(x*x+y*y)%modulus].add((x*y)**2%modulus)
        assert all(len(values) == 1 for values in products.values())


def check_special():
    site = Counter({1: 1})
    for exponents in ([0,1],)*4 + ([0,2], [0,2,4]):
        new_site = Counter()
        for index, count in site.items():
            for offset in exponents:
                new_site[index+offset] += count
        site = new_site
    quotient = cube_quotient((1,7),(5,5))
    assert quotient == [site[i] for i in range(len(quotient))]
    assert sum(quotient) == 96
    centered = 8
    for d in range(15):
        def size(idx):
            return comb(idx+d-1,d)

        drop = (sum(size(centered+j) for j in [-7,-1,1,7])
                - 2*sum(size(centered+j) for j in [-5,5]))
        assert drop == (0 if d<4 else
                        sum(q*comb(j+d-1,d-4) for j,q in enumerate(quotient) if q))
    z = Fraction(1), Fraction(7)
    def rotate_gaussian(z):
        x,y = z
        return (3*x-4*y)/5, (4*x+3*y)/5

    z = rotate_gaussian(z)
    assert z == (-5,5)
    z = rotate_gaussian(z)
    assert z == (-7,-1)
    assert all(v.denominator == 5 for v in rotate_gaussian(z))


def rotate(z):
    u,v = z
    assert (u-v)%2 == 0
    return (-u-3*v)//2, (u-v)//2


def check_three_cycle():
    def signature(z):
        a,b = z
        return abs(a), abs(b)

    seen = []
    for u in range(-12,13):
        for v in range(-12,13):
            if (u-v)%2:
                continue
            z = u,v
            triple = z,rotate(z),rotate(rotate(z))
            assert rotate(triple[-1]) == z
            assert len({a*a+3*b*b for a,b in triple}) == 1
            if len({signature(site) for site in triple}) == 3:
                seen.append(u*u+3*v*v)
    assert min(seen) == 28
    z = -1,-3
    totals = set()
    for name in [-7,5,-1]:
        u,v = z
        assert name == -1+Fraction(6*(u+2*v),7)
        z = rotate(z)
        assert (name*name-29)//4 == -1+Fraction(6*(z[0]+2*z[1]),7)
        rows = (7+u,7-u,21+v,21-v,25)
        totals.add((sum(x**3 for x in rows),
                    sum((x**3-x)//6 for x in rows),
                    sum((2*x**3+x)//3 for x in rows)))
    assert len(totals) == 1
    return totals.pop()


def check_forward_gaps():
    def quadratic(x):
        return (x*x-29)/4

    for a,b,r,s in [(0,5,3,4),(1,7,5,5),(1,8,4,7)]:
        for smallest in (8,9,17):
            center = smallest+b
            wider = [Fraction(center+i) for i in (-a,a,-b,b)]
            narrower = [Fraction(center+i) for i in (-r,r,-s,s)]
            cost = (a**4+b**4-r**4-s**4)//12
            previous_gap = previous_min = 0
            for j in range(6):
                gap = sum(wider)-sum(narrower)
                if j<2:
                    assert gap==0
                if j==2:
                    assert gap==Fraction(3*cost,8)
                if j>=3:
                    assert gap>=previous_min*previous_gap/2
                previous_gap, previous_min = gap, min(wider)
                wider = list(map(quadratic,wider))
                narrower = list(map(quadratic,narrower))


if __name__ == '__main__':
    print('Equal-shell comparisons through offset 120:', check_shells(120))
    check_minima()
    check_forward_gaps()
    check_special()
    print('Norm 50 costs exactly 96 unit fourth-difference stencils.')
    print('Three diagrams, smallest norm 28; cube, tetrahedral and octahedral heights:',
          check_three_cycle())
