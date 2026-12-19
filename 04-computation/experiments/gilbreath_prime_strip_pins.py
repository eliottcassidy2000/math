"""Same-bin lifts of consecutive primes, rough deletions and strip lists."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def least(n):
    return next((p for p in range(2, isqrt(n)+1) if not n % p), n)


LP = [0, 1]+[least(n) for n in range(2, 1510)]
P = [n for n in range(5, 1501) if LP[n] == n]


def depth(a):
    g = [(b-c)//2 for c, b in zip(a, a[1:])]
    for u in range(2, len(a)):
        g = [abs(b-c) for c, b in zip(g, g[1:])]
        if all(t % 3 == 1 for t in g):
            return u
    return None


def adjacent(p, z):
    if z >= p[0]:
        return None
    left = p[0]+2 if p[0] % 6 == 5 and p[0]+2 < p[1] else None
    right = p[-1]-2 if p[-1] % 6 == 1 and p[-1]-2 > p[-2] else None
    for n in range(p[0]+1, p[-1]):
        if n not in (left, right) and z < LP[n] < n:
            return None
    q = list(p)
    if left and z < LP[left]:
        q[0] = left
    if right and z < LP[right]:
        q[-1] = right
    return tuple(q)


def blocks():
    counts = Counter()
    for m in range(2, 8):
        for i in range(len(P)-m+1):
            p = tuple(P[i:i+m])
            k = tuple((a+1)//6 for a in p)
            u = depth(p)
            counts['sources'] += 1
            lifts = []
            for bits in product((-1, 1), repeat=m):
                q = tuple(6*t+b for t, b in zip(k, bits))
                if all(a < b for a, b in zip(q, q[1:])):
                    lifts.append((q, min(LP[a] for a in q), depth(q)))
            seen = set()
            for z in sorted({3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, p[0]}):
                counts['cutoffs'] += 1
                actual = adjacent(p, z)
                if actual:
                    seen.add(actual)
                adjacent_lifts = []
                strips = []
                r = isqrt(p[-1])
                R = sum(z < t and t*t > p[0]+2 for t in P if t <= r)
                compos = sum(z < LP[a] < a for a in range(p[0]+1, p[-1]))
                for q, smallest, v in lifts:
                    if smallest <= z:
                        continue
                    counts['rough'] += 1
                    check(z < p[0])
                    D = sum(LP[a] > z for a in range(q[0]+1, q[-1]))-(m-2)
                    check(D == compos+(p[0]-q[0]+q[-1]-p[-1])//2, p, q, z)
                    check(D >= R*(R+1)//2, p, q, z)
                    check(D >= sum(a != b for a, b in zip(p[1:-1], q[1:-1])))
                    if not D:
                        adjacent_lifts.append(q)
                    if v:
                        strips.append((q, v))
                    if u and v and p != q:
                        U = max(u, v)
                        check(D >= (m-2)//(U+1))
                        if m >= U+3:
                            check(z*z < p[U+1]+2)
                check(adjacent_lifts == ([actual] if actual else []), p, z)
                square_primes = [s for s in P if s <= r]
                if square_primes and square_primes[-1]**2 > p[0]+2:
                    s = square_primes[-1]
                    check(actual == (p if s <= z < p[0] else None), p, z)
                    counts['square'] += 1
                for U in range(2, m):
                    valid = [q for q, v in strips if v <= U]
                    if not valid:
                        continue
                    counts['lists'] += 1
                    if len(valid) > 1:
                        counts['multiple'] += 1
                    for a in range(m-U):
                        pinned = [j for j in range(a, a+U+1)
                                  if k.count(k[j]) > 1 or LP[12*k[j]-p[j]] <= z]
                        subs = {q[a:a+U+1] for q in valid}
                        check(len(valid) == len(subs) <= 2**(U+1-len(pinned)))
            check(len(seen) <= 3)
    check(len(set(adjacent((359, 367, 373, 379), z) for z in (7, 13, 19))) == 3)
    p = (47, 53, 59, 61, 67, 71, 73, 79)
    q = adjacent(p, 5)
    check(q == (49, 53, 59, 61, 67, 71, 73, 77))
    check(depth(p) == depth(q) == 7)
    print('finite counts', dict(counts))


def sieve():
    D = 55
    for A, Z in ((1, 11), (7, 55), (59, 55)):
        primes = [p for p in P if p <= D]
        residues = {p: {0} | {a for a in range(p) if p <= Z and (A*a+2) % p == 0}
                    for p in primes}
        fac = {n: [p for p in primes if n % p == 0] for n in range(1, D+1)}
        fac = {n: ps for n, ps in fac.items() if n == prod(ps)}
        g = {n: Q(prod(len(residues[p]) for p in ps), n) for n, ps in fac.items()}
        h = {n: prod(g[p]/(1-g[p]) for p in ps) for n, ps in fac.items()}
        G = sum(h.values())
        lam = {d: (-1)**len(fac[d])*sum(h[r] for r in fac if r % d == 0)/(G*g[d])
               for d in fac}
        check(lam[1] == 1 and all(abs(t) <= 1 for t in lam.values()))
        QF = sum(lam[a]*lam[b]*g[a]*g[b]/g[gcd(a, b)] for a in fac for b in fac)
        check(QF == 1/G)
        for n in range(1, 2049):
            good = all(n % p not in residues[p] for p in primes)
            value = sum(lam[d] for d, ps in fac.items() if all(n % p in residues[p] for p in ps))
            check(value**2 >= int(good))
    print('sieve weights verified')


if __name__ == '__main__':
    sieve()
    blocks()
