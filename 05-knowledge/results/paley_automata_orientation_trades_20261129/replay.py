from collections import Counter
from itertools import combinations


def paley(p):
    squares = {a*a % p for a in range(1,p)}
    return [sum(1 << ((i+r)%p) for r in squares) for i in range(p)]


def apply(a,x):
    y = 0
    while x:
        i = x & -x
        y ^= a[i.bit_length()-1]
        x ^= i
    return y


def flip(a,verts):
    b = a[:]
    for i,j in combinations(verts,2):
        b[i] ^= 1<<j
        b[j] ^= 1<<i
    return b


def conjugate(a,v):
    av = apply(a,v)
    return [col ^ (v if (av>>i)&1 else 0) ^ (av if (v>>i)&1 else 0)
            for i,col in enumerate(a)]


def defect(a,c,x):
    return apply(a,apply(a,x)^x) ^ (x if c else 0)


def rank(vecs):
    pivots = {}
    for x in vecs:
        while x:
            d = x.bit_length()
            if d not in pivots:
                pivots[d] = x
                break
            x ^= pivots[d]
    return len(pivots)


def histogram(a):
    p = len(a)
    u = {0}
    for i in range(1,p):
        x = a[0]^a[i]
        if x not in u:
            u |= {x^y for y in u}
    assert len(u) == 1 << ((p-1)//2)
    return Counter(x.bit_count() for x in u) + Counter(p+1-x.bit_count() for x in u)


def paths(a):
    p = len(a)
    dp = [[0]*p for _ in range(1<<p)]
    for i in range(p):
        dp[1<<i][i] = 1
    for mask in range(1,1<<p):
        for i,n in enumerate(dp[mask]):
            if not n:
                continue
            remain = a[i] & ~mask
            while remain:
                j = remain & -remain
                dp[mask|j][j.bit_length()-1] += n
                remain ^= j
    return sum(dp[-1])


def valid(a,c):
    p = len(a)
    assert all(not col & (1<<i) and col.bit_count()%2==1 for i,col in enumerate(a))
    assert all(((a[i]>>j)^(a[j]>>i))&1 for i,j in combinations(range(p),2))
    assert not any(defect(a,c,1|(1<<i)) for i in range(1,p))


def main():
    for p in [7,11,19,23,31,67]:
        a = paley(p)
        c = int(p%8==3)
        valid(a,c)
        if p in (7,23):
            expected = ({0:1,4:14,8:1} if p==7 else {0:1,8:759,12:2576,16:759,24:1})
            assert histogram(a)==expected
        if p<=23:
            for tri in combinations(range(p),3):
                if any(sum((a[i]>>j)&1 for j in tri)!=1 for i in tri):
                    continue
                b = flip(a,tri)
                assert rank(defect(b,c,1|(1<<i)) for i in range(1,p))==4
    for p in [7,11]:
        a = paley(p)
        v = (1<<6)-1
        b = conjugate(a,v)
        valid(b,int(p%8==3))
        observed = (paths(a), paths(b), sorted(i.bit_count() for i in b))
        assert observed == ((189, 189, [3]*7) if p==7 else (95095, 52083, [1]+[5]*9+[9]))
        print(p,*observed)


if __name__ == '__main__':
    main()
