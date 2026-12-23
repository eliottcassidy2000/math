"""Unit-endpoint normal form, inverse cylinder, finite sharp controls."""
from functools import lru_cache
from collections import defaultdict
from itertools import product
from math import gcd

def carry(x):
    if x == 0:
        return 0
    q,b = divmod(x,2)
    return carry(q)+b*(q+q%2)

def reverse(t,x):
    return int(format(x,'0%db'%t)[::-1],2)

def step(parent,t,x):
    h,k,s=parent
    if not t:
        if h==1 or x:
            raise ValueError((parent,t,x))
        return (h+k-s,h+k,h-s)
    if x<0 or x%2 or x>=1<<t:
        raise ValueError((t,x))
    return ((1+x-carry(x))*h+((1<<t)-reverse(t,x))*k-(x>>(t-1))*s,
            (x+1)*h+(1<<t)*k,h)

def decode(now):
    """A returned None for the final parent's s means that the letter erases it."""
    H,K,S=now
    if H<=1 or H%2==0 or not (H<=K<2*H and 0<2*S<H):
        raise ValueError(now)
    if 0<K-H<S:
        t,x=0,0
        h,k,s=S+K-H,H-S,K-H
    else:
        h,k,t,x=S,K-S,0,0
        while k>=2*h:
            b=k%2
            x+=b<<t
            t+=1
            k=(k-b*h)//2
        if not t or x%2:
            raise ValueError(now)
        tmp=step((h,k,0),t,x)[0]-H
        if x>>(t-1):
            s=tmp
        else:
            if tmp:
                raise ValueError(now)
            s=None
    if not (1<=h<H and h%2 and h<=k<2*h):
        raise ValueError(now)
    if s is not None and not ((h,k,s)==(1,1,1) or 0<2*s<h):
        raise ValueError(now)
    return (t,x),(h,k,s)

def literal(r,t,x):
    """Ordinary matrices with the root last. Add the t gap vertices then the new root."""
    n=len(r)
    c=n+t
    out=list(r)
    out[-1]|=1<<c
    for i in range(t):
        adj=(1<<n)-1
        adj|=(1<<c)-(1<<(n+i+1))
        out.append(adj | (((x>>i)&1)<<c))
    out.append(((1<<c)-1)^((1<<(n-1))|(x<<n)))
    return tuple(out)

def actual(r):
    n=len(r)
    cap=(1<<n)-1
    @lru_cache(None)
    def end(S,i):
        q=S^(1<<i)
        return sum(end(q,j) for j in range(n) if (q>>j)&1 and (r[j]>>i)&1) if q else 1
    @lru_cache(None)
    def count(S):
        return sum(end(S,i) for i in range(n) if (S>>i)&1) if S else 1
    assert end(cap,n-1)==1
    k=sum(end(t|(1<<(n-1)),n-1)*count(((1<<(n-1))-1)^t) for t in range(1<<(n-1)))
    def begin(S,i):
        q=S^(1<<i)
        return sum(begin(q,j) for j in range(n) if (q>>j)&1 and (r[i]>>j)&1) if q else 1
    return count(cap),k,begin(cap,n-1)

def main():
    full=[defaultdict(set) for _ in range(10)]
    roots=[set() for _ in range(10)]
    def tree(r,parent,reversible):
        n=len(r)
        assert actual(r)==parent
        if reversible:
            assert parent not in roots[n] and gcd(*parent)==1
            roots[n].add(parent)
        h,k,s=parent
        for t in range(int(n==1),9-n):
            for x in range(0,1<<t,2):
                b=step(parent,t,x)
                (tt,xx),(hh,kk,ss)=decode(b)
                assert (tt,xx,hh,kk)==(t,x,h,k)
                injective=(not t) or x>=1<<(t-1)
                assert ss==(s if injective else None)
                full[n+t+1][b].add((t,x,parent))
                tree(literal(r,t,x),b,n==1 and t==1 or reversible and injective)
    tree((0,),(1,1,1),False)
    for n in range(3,10):
        print(n,len(full[n]),len(roots[n]))
    assert [len(x) for x in roots[3:]]==[1,1,1,2,5,12,28]
    assert full[7][(27,27,9)]=={(1,0,(9,9,3)),(1,0,(9,9,1))}
if __name__=='__main__':
    main()
