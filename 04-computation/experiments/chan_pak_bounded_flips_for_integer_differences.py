"""Marked one-apex integer differences with a bounded-cost successor."""
from collections import Counter
from itertools import product
from functools import lru_cache


def check(ok):
    if not ok:
        raise ArithmeticError("failed counter check")


def g(w):
    h = 1
    prefix = 0
    for x in w:
        if not x:
            h += prefix+(prefix&1)
        prefix = 2*prefix+x
    return h


def dp(w):
    n = len(w)
    row = [((1<<n)-(2<<i))+((1-x)<<n) for i,x in enumerate(w)]
    row.append(sum(x<<i for i,x in enumerate(w)))

    @lru_cache(None)
    def paths(i,s):
        if s==0:
            return 1
        return sum(paths(j,s^(1<<j)) for j in range(n+1) if (s & row[i])>>j&1)
    return sum(paths(j,((2<<n)-1)^(1<<j)) for j in range(n+1))


def bits(x,k):
    return tuple(int(d) for d in format(x,'0%db'%k))


def pair(a,b,k):
    left,right = bits(2*a,k+2),bits(2*b,k+2)
    f = g(left)+g(right)-1+8*a*b
    row = left+(0,)+tuple(1-z for z in reversed(right))
    other = left+(1,)+row[k+3:]
    check(g(row)==f+2*a and g(other)==f+2*b)
    check(row[0]==1 and row[-1]==0)
    return row,other


def advance(p,m,k):
    # p, m are disjoint masks. k is the common high guard.
    z = (p|m) & -(p|m)
    if z & p:
        p ^= z
        m |= z
        if m & (2*z):
            m ^= 2*z
        else:
            p |= 2*z
    if m & 1:
        m ^= 1
    else:
        p |= 1
    return p,m,max(k,p.bit_length(),m.bit_length())


def run():
    for k in range(1,3):
        for a,b in product(range(1<<k,2<<k),repeat=2):
            for w in pair(a,b,k):
                check(dp(w)==g(w))
    p,m,k = 0,0,1
    history = Counter()
    for n in range(16385):
        check(p-m==n and not p&m and (1<<k) <= 4*(n+1))
        last=0
        for i in range(k):
            d=((p>>i)&1)-((m>>i)&1)
            if d:
                check(last!=1 or d!=1)
                last=d
        a,b = m+(1<<k),p+(1<<k)
        w,z = pair(a,b,k)
        check(23<=g(w)<=g(z)<650*(n+1)**2 and g(z)-g(w)==2*n)
        if n:
            off=k-old
            flips=sum(x!=y for x,y in zip(prev,w[off:]))
            check(0<=off<=1 and flips<=4)
            history[off,flips]+=1
        old,prev=k,w
        p,m,k=advance(p,m,k)
    print("addition pairs, flips",sorted(history.items()))
    # An edit of <=3 powers summing to one has no net effect above bit two.
    terms = [d<<i for i in range(12) for d in (-1,1)]
    for seq in product(terms+[0],repeat=3):
        if sum(seq)==1:
            check(sum(v for v in seq if abs(v)>=8)==0)
    print("last value",n,g(w),g(z),"order",len(w)+1)


if __name__=='__main__':
    run()
