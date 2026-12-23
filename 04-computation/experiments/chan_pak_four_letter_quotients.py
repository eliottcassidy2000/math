"""Exact checks for the difference under reversing the two-apex edge."""
from collections import Counter
from functools import lru_cache
from itertools import product


def check(ok):
    if not ok:
        raise ArithmeticError("two-apex edge check failed")


def swap(w):
    return tuple((x >> 1) + 2*(x & 1) for x in w)


def num(bits):
    out = 0
    for x in bits:
        out = 2*out+x
    return out


@lru_cache(None)
def slot(w):
    # Slots before, between, after the apices. Only surviving first bits allowed.
    if not w:
        return Counter({(True, None, False): 1})
    x = w[-1]
    d = Counter()
    for (a, b, c), h in slot(w[:-1]).items():
        d[x < 2, b, c] += h
        if b is not None or x >= 2:
            d[a, x % 2 == 0, c] += h
        if c or x % 2:
            d[a, b, True] += h
    return d


def count(w):
    h = 0
    for y, edge in ((w, True), (swap(w), False)):
        for (a, b, c), n in slot(y).items():
            if a and (edge if b is None else b):
                h += n
    return h


def by_subsets(w, cycle=False):
    # Independent directed Hamiltonian path DP. Optional terminal cyclic triangle.
    n = len(w)
    N = 2+n+3*cycle
    out = [0]*N
    for i in range(N):
        for j in range(i+1, N):
            if i < 2 <= j:
                forward = j < n+2 and (w[j-2] >> (1-i)) & 1
            else:
                forward = not (cycle and i == N-3 and j == N-1)
            u,v = (i,j) if forward else (j,i)
            out[u] |= 1 << v
    a = [Counter() for i in range(1 << N)]
    for i in range(N):
        a[1 << i][i] = 1
    for mask, row in enumerate(a):
        for i, value in row.items():
            left = out[i] & ~mask
            while left:
                bit = left & -left
                left -= bit
                a[mask | bit][bit.bit_length()-1] += value
    return sum(a[-1].values())


def change(w, h=1, K=1):
    # K=h=1 corresponds to the bare word if the endpoint term is restored.
    if not w:
        return 0
    u = [x >> 1 for x in w]
    v = [x & 1 for x in w]
    def reading(a, b):
        q = b[0] + sum((1-a[i])*b[i+1] for i in range(len(w)-1))
        p = 0
        for i, j in zip(a, b):
            q += p*(1-i)
            p = 2*p+j
        return q
    d = reading(u, v)-reading(v, u)
    if K == h:
        return d + v[-1]-u[-1]
    return h*d+(K-h)*(num(v)-num(u))


def distinct(w):
    if w[0] == 3:
        return next((i for i, x in enumerate(w) if i and x), len(w))
    return next((i for i, x in enumerate(w) if x & (3-w[0])), len(w))


def main():
    check(by_subsets((1,0)) == 5)
    buckets = Counter()
    samples = {}
    for n in range(1, 8):
        for w in product(range(4), repeat=n):
            z = swap(w)
            H, R = count(w), count(z)
            check(H-R == change(w))
            if n <= 4:
                check(H == by_subsets(w))
                # Terminal C3 has 3 one-slot paths and 6+6=12 two-slot covers.
                check(by_subsets(w, True)-by_subsets(z, True) == change(w, 3, 12))
            if n <= 6:
                for t in (1, 2, 3):
                    check(count(w+(0,)*t)-count(z+(0,)*t) == change(w, 1, 2**t))
            if n < 2 or w[0] == 0 or w[-1] == 3:
                continue
            if H-R == 2:
                buckets[n] += 1
                samples.setdefault(R, ''.join(map(str,w)))
            check(max(H,R) >= 2**(n-2))
            a, b = distinct(w), distinct(tuple(3-x for x in w[::-1]))
            if a+b <= n-2:
                check(min(H,R) >= 2**(a+b-2)*3**(n-a-b-2))
            m = n//2
            x, y = [num((j >> l) & 1 for j in w[:m]) for l in (1,0)]
            p, q = [num(1-((j >> l) & 1) for j in w[m:][::-1]) for l in (1,0)]
            check(abs(H-R-y*p+x*q) <= 2*(2**m+2**(n-m))+2)
    check(23 not in samples and samples[61] == '110332')
    check(by_subsets((1,0,2,1)) == 23 and by_subsets((1,1,2,1)) == 25)
    w = (1,1,0,3,3,2)
    check(by_subsets(w) == 63 and by_subsets(swap(w)) == 61)
    for k in range(9):
        for P in product(range(2), repeat=k):
            check(change(P+w+tuple(3-i for i in P[::-1])) == 2)
    print('Normalized words with signed change +2', sorted(buckets.items()))
    print('First missing lower height >=23 within this cutoff',
          next(x for x in range(23,50000,2) if x not in samples))
    print('Examples', [(x, samples.get(x)) for x in (23, 61, 63, 674+1)])
    check(6**(2*968) > 2**5000 and 3**(2*947) > 2**3000)


if __name__ == '__main__':
    main()
