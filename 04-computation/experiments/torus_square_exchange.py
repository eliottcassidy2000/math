"""Finite-exact controls for research/torus-square-exchange.md. Python 3.9+."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, gcd, isqrt, prod


def score(a, b, c):
    return Q((a+b+c)*(a*b+b*c+c*a), 2*a*b*c) - 3


def reciprocal(a, b, c):
    x, y, z = sorted((a, b, c))
    return y*z < x*(y+z)


def subdivisions():
    seen = good = 0
    for k in range(2, 13):
        L = 1 << k
        hits = []
        for a in range(1, L//3+1):
            for b in range(a, (L-a)//2+1):
                c = L-a-b
                seen += 1
                if b*c >= a*(b+c):
                    continue
                good += 1
                if L*(a*b+b*c+c*a) % (2*a*b*c) == 0:
                    hits.append((a, b, c))
                    assert score(a,b,c) == 2
        assert hits == [(L//4, L//4, L//2)]
    print("Unordered subdivisions, L=4,...,4096 dyadic:", seen,
          "reciprocal triangles:", good, "one integral shape per L")
    for m in range(2, 65):
        best = Q(3*(m-1), (m+1)*(2*m-1))
        for i in range(m+1):
            for h in range(m-i+1):
                p = (i, h, m-i-h)
                a = [m+x for x in p]
                gap = 2-score(*a)
                assert reciprocal(*a)
                assert gap == sum(Q(x*(m-x), m*(m+x)) for x in p)
                assert (gap == 0) == (m in p)
                if gap:
                    assert gap >= best
                    assert (gap == best) == (sorted(p) == [0,1,m-1])
    print("Marked mixtures, 2 through 64 cells: sharp gap and equality verified")


def parts(n, lo=1):
    if n == 0:
        yield ()
    else:
        for a in range(lo, n+1, 2):
            for tail in parts(n-a, a):
                yield (a,) + tail


def exact(n):
    terms = defaultdict(Q)
    for p in parts(n):
        # Unnormalized orbit count, computed before removing the common power.
        orbits = sum(a//2 for a in p) + sum(gcd(a,b) for a,b in combinations(p,2))
        denominator = prod(p)*prod(factorial(x) for x in Counter(p).values())
        terms[len(p)] += Q(1 << orbits, denominator)
    return {c: z/(1 << (n//2)) for c,z in terms.items()}


def v2(n):
    return (n & -n).bit_length()-1


def low(x, mod):
    return x.numerator*pow(x.denominator, -1, mod) % mod


def special(j):
    if j % 2 == 0:
        return j == 2
    p = next((i for i in range(3, isqrt(j)+1, 2) if j%i == 0), j)
    while j%p == 0:
        j //= p
    return p%4 == 3 and j == 1


def masked_digit(d):
    # floor(2^d (sqrt(5)-1)/2), with no floating point.
    def prefix(k):
        return (isqrt(5 << (2*k))-(1 << k))//2
    return (prefix(d) ^ prefix(d+1)) & 1


def counts():
    for j in range(2, 33):
        z = exact(2*j)
        u = sum(z.values())
        assert u.denominator == 1 and (int(u)%2 == special(j))
        if j == 32:
            assert [low(z[c],512) for c in (2,4)] == [304,408]
            assert low(u,512) == 200 and v2(int(u)) == 3
            print("Order 64 mod 512, sectors 2,4,rest and total:",
                  [low(z[c],512) for c in (2,4)] + [low(u-z[2]-z[4],512),low(u,512)])
            print("Valuation of the unnormalized count:", 32+v2(int(u)))
    print("All odd cycle partitions, even orders 4 through 64: parity verified")
    bits = []
    for d in range(1, 16):
        j = 1 << d
        mod = 1 << (d+1)
        s = count = 0
        for t in range(1, j, 2):
            w = j*j-t*t
            s += pow(w, -1, mod)
            f = score(j-t, j+t, 2*j)
            assert (f+2)*w == 4*j*j
            passed = reciprocal(j-t, j+t, 2*j)
            assert passed == (t*t+4*j*t < j*j)
            count += passed
        assert v2(s%mod) == d-1
        if d >= 2:
            assert count%2 == masked_digit(d)
            bits.append(str(count%2))
        if d >= 5:
            # Repeated singleton terms of the four-cycle sector modulo 16.
            r = sum(8 for a in range(1,j-1,2) if gcd(a, 2*j-2) == 1)
            prime = all((j-1)%a for a in range(2, isqrt(j-1)+1))
            assert (s+r)%16 == 8*prime
    print("Two-cycle valuations d=1..15 and Mersenne specialization d=5..15 verified")
    print("Reciprocal-triangle restricted parity d=2..15:", ''.join(bits))


def exchange():
    assert [k for k in range(100) if isqrt(7*3**k+1)**2 == 7*3**k+1] == [2]
    off = [t for t in range(1,32,2) if reciprocal(32-t,32+t,64)]
    assert off == [1,3,5,7]
    print("Order 64 admissible odd offsets:", off)
    assert score(31,33,64)-2 == Q(4,1023)
    print("Scores at (32,32,64) and (31,33,64):", score(32,32,64),score(31,33,64))
    old = [1,8,28,21,4,32,17,19,30,6,3,13,12,24,25,11,5,31,18,7,29,20,16,9,27,22,14,2,23,26,10,15]
    i,j = old.index(31),old.index(16)
    new = old[:i] + old[i:j][::-1] + [33] + old[j:]
    def edges(path):
        assert sorted(path) == list(range(1,len(path)+1))
        E = {tuple(sorted(e)) for e in zip(path,path[1:]+path[:1])}
        assert all(isqrt(a+b)**2 == a+b for a,b in E)
        return E
    A,B = edges(old),edges(new)
    assert A-B == {(5,31),(16,20)}
    assert B-A == {(5,20),(31,33),(16,33)}
    print("Cycle edit verified; no uniqueness search")


if __name__ == "__main__":
    subdivisions()
    counts()
    exchange()
