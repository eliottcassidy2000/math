from collections import Counter
from itertools import combinations,permutations,product
from functools import lru_cache

def rules(n):
    return [frozenset(x if m>>i&1 else n-x for i,x in enumerate(range(1,(n+1)//2)))
            for m in range(1<<(n//2))]

def canon(s,p):
    s=tuple(s)
    return min(tuple(sorted(a*x%p for x in s)) for a in range(1,p))

def board(n,s):
    return [sum(1<<((i+x)%n) for x in s) for i in range(n)]

def paths(a):
    n=len(a); maxmask=(1<<n)-1
    f=[[0]*n for _ in range(1<<n)]
    for i in range(n):f[1<<i][i]=1
    for s in range(1,1<<n):
        for i,h in enumerate(f[s]):
            if not h:continue
            r=a[i]&~s
            while r:
                b=r&-r
                f[s|b][b.bit_length()-1]+=h
                r^=b
    return sum(f[-1])

def partcovers(a):
    n=len(a)
    P=[0]*(n+1)
    for q in permutations(range(n)):
        req=sum((not (a[i]>>j&1))<<k for k,(i,j) in enumerate(zip(q,q[1:])))
        for cuts in range(1<<(n-1)):
            if req&cuts==req:P[1+cuts.bit_count()]+=1
    return P

def inflated(q, blocks):
    n=len(q); L=tuple(len(v)-1 for v in blocks)
    @lru_cache(None)
    def go(state,i):
        npaths=1
        for k,s in enumerate(state):npaths*=blocks[k][s]
        for j in range(n):
            if q[i]>>j&1 and state[j]<L[j]:
                x=state[:j]+(state[j]+1,)+state[j+1:]
                npaths+=go(x,j)
        return npaths
    return sum(go(tuple(int(j==i) for j in range(n)),i) for i in range(n))

def main():
    U={1,3,7,9}
    assert {pow(3,i,10) for i in range(4)}==U
    assert {i for i in range(1,11) if len({pow(i,k,11) for k in range(10)})==10}=={2,6,7,8}
    reps=sorted(set(canon(s,11) for s in rules(11)))
    expected=[(93027,14937),(93467,15381),(92411,15345),(95095,15745)]
    print('steps   spatial stabilizer   H11   H10   exponent-3 image')
    for i,s in enumerate(reps):
        a=board(11,s)
        g=sum({x*b%11 for x in s}==set(s) for b in range(1,11))
        pair=paths(a),paths([row>>1 for row in a[1:]])
        assert pair==expected[i] and g==[1,1,1,5][i]
        image=canon((pow(x,3,11) for x in s),11)
        assert image==reps[[0,2,1,3][i]]
        print(s,g,*pair,image)
    assert len(reps)==4 and len({canon(s,5) for s in rules(5)})==1
    a=board(5,[1,2]); h=partcovers(a)
    print('five-cover profile',h)
    n=inflated(a,[h]*5)
    print('25-point Galois-invariant tournament H',n)
    assert paths(a)==15 and n==2398512090439546875 and n%(5**6)==0
    for j in [1,2]:
        b=a[:];b[0]^=1<<j;b[j]^=1
        pr=partcovers(b)
        print('internal orbit',j,pr,inflated(a,[pr,h,h,h,h]))
    inv=[s for s in rules(25) if {6*x%25 for x in s}==s]
    assert len(inv)==16
    for s in inv:
        for r in [1,2,3,4]:
            opts={r+5*i for i in range(5)}
            assert opts<=s or not (opts&s)
    print('16 rules split into 5-by-5 homogeneous blocks')

if __name__=='__main__':main()
