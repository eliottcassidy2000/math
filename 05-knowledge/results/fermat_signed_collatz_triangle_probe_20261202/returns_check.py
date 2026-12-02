"""Construct circular tournament observations from genuine positive Collatz shadows."""
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chanpak_absolute_entropy_27_31_33"))
from geometry_check import cut_entropy


def odd_step(x, sign=1):
    y = 3*x+sign
    return y // (abs(y) & -abs(y))


def word(radius):
    if radius not in (1,5,17):
        raise ValueError("choose a proved cycle representative 1, 5, or 17")
    x, exponents = radius, []
    while True:
        value = 3*x-1
        power = (value & -value).bit_length()-1
        exponents.append(power)
        x = value >> power
        if x == radius:
            return tuple(exponents)


def board(points,q):
    if len(set(points)) != len(points):
        raise ValueError("repeated site")
    return tuple(sum(1 << j for j,y in enumerate(points) if 0 < (y-x)%q <= q//2)
                 for x in points)


def signed_order(order,signs):
    n = len(order)
    return tuple(sum(1 << j for j in range(n) if i != j and
                     (int(order[i]<order[j]) ^ signs[i] ^ signs[j])) for i in range(n))


def circle_centers(rows):
    n = len(rows)
    if any(row < 0 or row >= 1 << n or (row >> i & 1) for i,row in enumerate(rows)):
        raise ValueError("invalid row")
    if any((rows[i] >> j & 1) == (rows[j] >> i & 1) for i in range(n) for j in range(i)):
        raise ValueError("exactly one arc per pair is required")
    signs = [row & 1 for row in rows]  # Switch the in-neighbors of vertex zero.
    degrees = [sum(((row >> j) & 1)^signs[i]^signs[j] for j in range(n) if j != i)
               for i,row in enumerate(rows)]
    order = [n-1-d for d in degrees]
    if sorted(order) != list(range(n)) or signed_order(order,signs) != tuple(rows):
        raise ValueError("the board is outside the locally transitive class")
    return [Fraction(i,2*n)+Fraction(s,2) for i,s in zip(order,signs)]


def positive_start(radius, exponent_budget, q, displacement):
    depth = 1 << (exponent_budget+1)
    h = (displacement*pow(depth,-1,q)) % q
    smallest = radius//depth + 1
    if h < smallest:
        h += (smallest-h+q-1)//q * q
    return depth*h-radius


def construct(rows,q,radius=1,stride=None):
    """Return a positive start and stride in complete shadow circuits; q must exceed the proved bound."""
    n = len(rows)
    if n < 2 or not 1 < q or gcd(q,6) != 1:
        raise ValueError("at least two sites and a modulus coprime to six are needed")
    centers = circle_centers(rows)
    valuations = word(radius)
    a0 = 3**len(valuations)
    if stride is None:
        stride = 1
        while a0**stride <= 2*n:
            stride += 1
    if stride < 1:
        raise ValueError("stride must be positive")
    a,b = a0**stride, 2**(sum(valuations)*stride)
    if not a>b or a<=2*n:
        raise ValueError("choose a longer stride")
    k_first,k_last = b**(n-1),a**(n-1)
    if q*(a-2*n) <= n*a*(k_last-k_first):
        raise ValueError("modulus below the sufficient uniform bound")
    phases = centers[:]
    for i in range(n-2,-1,-1):
        j = round(a*centers[i]-b*phases[i+1])
        phases[i] = ((b*phases[i+1]+j)/a) % 1
    u = pow(k_first,-1,k_last)
    v = (1-u*k_first)//k_last
    t = (u*phases[0]+v*phases[-1]) % 1
    coefficients = [a**i*b**(n-1-i) for i in range(n)]
    assert all((k*t)%1 == y for k,y in zip(coefficients,phases))
    phase_label = round(q*t) % q
    start = positive_start(radius,sum(valuations)*stride*(n-1),q,k_first*phase_label)
    return start,stride


def sample(x,step_count,n,q):
    points = []
    for i in range(n):
        points.append(x%q)
        if i+1<n:
            for _ in range(step_count):
                x = odd_step(x)
    return board(points,q)


@lru_cache(None)
def raw(rows):
    return bytes(cut_entropy(rows,s) for s in range(1,32))


def tables_and_clocks():
    results = {}
    for p in (5,17,257,65537):
        by_start = []
        for r in (1,5,17):
            w = word(r)
            z = (3**len(w) * pow(2,-sum(w),p))%p
            h = 1
            while pow(z,h,p) != 1:
                h *= 2
            header = (z,h,(p-1)//h)
            if h < 6:
                by_start.append((r,header,None))
                continue
            powers = [pow(z,j,p) for j in range(6)]
            witnessed = {}
            for u in range(1,(p+1)//2):
                rows = board([u*y%p for y in powers],p)
                witnessed.setdefault(rows,u)
            by_start.append((r,header,(len(witnessed),len({raw(rows) for rows in witnessed}))))
            if (p,r)==(65537,17):
                all_round = {
                    signed_order((0,)+perm,[0]+[(mask>>j)&1 for j in range(5)])
                    for perm in permutations(range(1,6)) for mask in range(32)
                }
                assert len(all_round)==3840 and witnessed.keys()==all_round
                # Pick one literal positive start from every one of the 3,840 boards.
                for rows,u in witnessed.items():
                    x = positive_start(r,5*sum(w),p,u)
                    assert sample(x,len(w),6,p) == rows
        results[p] = by_start
    return results


def main():
    expect = {1:(1,),5:(1,2),17:(1,1,1,2,1,1,4)}
    assert {r:word(r) for r in expect}==expect
    for p,records in tables_and_clocks().items():
        print(p,records)
    total = 0
    for n in range(3,11):
        for bits in (0,1,(1<<n)//3,(1<<n)-2):
            order = (0,)+tuple(reversed(range(1,n)))
            rows = signed_order(order,[(bits>>i)&1 for i in range(n)])
            q = 6*3**(n*(n+3))+1
            x,stride = construct(rows,q)
            assert sample(x,stride,n,q)==rows
            total += 1
    print("positive multi-order constructors",total)


if __name__ == "__main__":
    main()
