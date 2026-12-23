"""Exact one-contact interpolation, two-cover flip and six-vertex edit checks."""
from functools import lru_cache
from itertools import combinations, permutations
from math import isqrt


def check(x):
    if not x:
        raise ArithmeticError("failed certificate")


def gray(n):
    walk = [0]
    for i in range(n):
        walk.append(walk[-1] ^ (1 << i))
        old = list(range(i))
        if i == n-1:
            old.remove(n-3)
        for j in old:
            walk.append(walk[-1] ^ (1 << j))
    return walk


def det(seq, n):
    def row(x):
        z = [x >> i & 1 for i in range(n)]
        return [1]+z+[z[i]*z[j] for i,j in combinations(range(n),2)]

    m = len(seq)
    check(m == n*(n+1)//2)
    check(all((x^y).bit_count()==1 for x,y in zip(seq,seq[1:])))
    a = list(map(row,seq))+[[0]+[1]*m]
    old,sign = 1,1
    for i in range(m):
        j = next(j for j in range(i,m+1) if a[j][i])
        a[i],a[j] = a[j],a[i]
        sign *= 1 if i == j else -1
        for k in range(i+1,m+1):
            for t in range(i+1,m+1):
                w = a[i][i]*a[k][t]-a[k][i]*a[i][t]
                check(w % old == 0)
                a[k][t] = w//old
        old = a[i][i]
    return sign*a[m][m]


def counts(n):
    pairs = list(combinations(range(n),2))
    out = [0]*(1<<len(pairs))
    for p in permutations(range(n)):
        forced = on = 0
        for i,j in zip(p,p[1:]):
            bit = 1 << pairs.index(tuple(sorted((i,j))))
            forced |= bit
            if i<j:
                on |= bit
        free = len(out)-1-forced
        v = free
        while True:
            out[v|on] += 1
            if v == 0:
                break
            v = (v-1)&free
    return out


def base(m,n):
    a = [0]*n
    for k,(i,j) in enumerate(combinations(range(n),2)):
        if not (m >> k & 1):
            i,j = j,i
        a[i] |= 1 << j
    return a


def mask(t):
    return sum(((t[i]>>j)&1)<<k for k,(i,j) in enumerate(combinations(range(len(t)),2)))


def extend(t,x):
    return [s+((1-(x>>i&1))<<len(t)) for i,s in enumerate(t)] + [x]


def pq(t):
    n = len(t)

    @lru_cache(None)
    def p(s,last):
        if not s:
            return 1
        return sum(p(s^(1<<i),i) for i in range(n) if s&t[last]&(1<<i))

    def h(s):
        return sum(p(s^(1<<i),i) for i in range(n) if s>>i&1) if s else 1
    full = (1<<n)-1
    return h(full),sum(h(i)*h(full^i) for i in range(full+1))


def main():
    for n in range(3,11):
        check(abs(det(gray(n),n)) == 1)
    seq = [1,3,7,6,14,10,11,9,13,12,28,24,26,18,19]
    path = [8,1,15,10,6,3,13,12,4,5,11,14,2,7,9]
    check(det(seq,5) == -1)
    check(len({min(x,x^31) for x in seq[1:]})==10)
    check(all(x.bit_count() in (2,3) for x in seq[1:]))
    edges = {(i,j) for i,j in combinations(range(1,16),2) if isqrt(i+j)**2==i+j}
    check(edges == {(1,3)} | {tuple(sorted(e)) for e in zip(path,path[1:])})
    check((seq[1]^seq[5]).bit_count()==2)
    print("Gray determinant -1, square-sum labels", path)
    tab = counts(6)
    old = counts(5)
    for m in range(1024):
        t = base(m,5)
        val = [tab[mask(extend(t,x))] for x in range(32)]
        check(sum(a*val[x] for a,x in zip([3,0,-1,1,-2,1,1,-2,-1,3,-2,2,-2,2,-2],seq)) == old[m])
        for x in range(32):
            bits = [1<<i for i in range(5) if x>>i&1]
            check(val[x] == old[m] + sum(val[i]-old[m] for i in bits)
                  + sum(val[i|j]-val[i]-val[j]+old[m] for i,j in combinations(bits,2)))
    t = [12,29,8,0,13]
    check([tab[mask(extend(t,x))] for x in seq] == [5,19,15,15,5,9,9,3,1,1,3,5,11,23,23])
    print("1024 parents and 32768 extensions")
    chain = [10982,10978,27378,27379,19187,19155]
    check(mask(extend(t,seq[-1]))==chain[0])
    check([tab[x] for x in chain]==list(range(23,34,2)))
    check(sum((x^y).bit_count() for x,y in zip(chain,chain[1:]))==6)
    check(not any(tab[x^1<<i]==27 for x in range(1<<15) if tab[x]==25 for i in range(15)))
    print("optimal six flips", chain)
    for n in range(1,6):
        for m in range(1<<(n*(n-1)//2)):
            r = base(m,n)
            h,q = pq(r)
            a = r
            for j in range(3):
                a = extend(a,0)
            a = extend(a,(1<<(n+1))-1)
            check(pq(a)[0]==6*q-h)
            a[n] ^= 1<<(n+2)
            a[n+2] ^= 1<<n
            check(pq(a)[0]==6*q+h)
    print("two-cover flip all labeled seeds of orders one through five")


if __name__ == '__main__':
    main()
