#!/usr/bin/env python3
from collections import Counter
from functools import lru_cache
from math import comb

def C(n,d):
    return comb(n,d) if n>=d else 0

def T(x):
    return (x*x*x-x)//6

def hist(rows):
    return [(sum(x),sum(a*a for a in x),sum(map(T,x))) for x in rows]

def packets():
    five=((0,1,3,3,3),(0,2,2,2,4),(1,1,1,3,4))
    six=((0,1,2,4,4,4),(0,1,3,3,3,5),(0,2,2,2,4,5),(1,1,1,3,4,5))
    carry=((3,3,4,7,7),(2,3,6,6,7),(3,3,5,5,8),(2,4,4,7,7))
    assert hist(five)==[(10,28,h) for h in (12,13,14)]
    assert hist(six)==[(15,53,h) for h in range(31,35)]
    opposite=((2,5,7,8,8),(3,4,7,7,9),(2,6,6,7,9),(3,5,5,8,9))
    assert hist(opposite)==[(30,q,h) for q,h in zip((206,204,206,204),range(245,249))]
    assert hist(carry)==[(24,q,h) for q,h in zip((132,134,132,134),range(130,134))]
    for t in range(0,12,2):
        H=[x[2] for x in hist(tuple(tuple(a+t for a in row) for row in carry))]
        assert [x-H[0] for x in H]==[0,t+1,2,t+3] and len({x%4 for x in H})==4
    states={(0,0,0)}
    for _ in range(5):
        states={((s+x)%8,(q+x*x)%8,(h+T(x))%4) for s,q,h in states for x in range(8)}
    assert max(sum((s,q,h) in states for h in range(4)) for s,q,_ in states)==3
    print('five, six and controlled-carry packets verified')

def dyadic():
    for d in (2,3,4,7,57):
        a=1<<(d.bit_length()-1)
        Q=lambda n:C(a-1+a*n,d)
        for j in range(1,9):
            m=1<<j
            assert len({Q(x)%m for x in range(m)})==m
    print('one-term dyadic ports verified through mod 256')

def prefix(d,lim):
    coins=[]; j=0
    while comb(d+j,d)<=lim:
        coins.append((j,comb(d+j,d)))
        j+=1
    mask=(1<<(lim+1))-1
    layers=[1]
    while layers[-1]!=mask:
        p=layers[-1]
        q=p
        for j,x in coins:
            q|=(p<<x)&mask
        layers.append(q)
    missing=mask^layers[-2]
    first=(missing&-missing).bit_length()-1
    return coins,layers,first

def row7():
    coins,layers,first=prefix(7,1000000)
    assert (len(layers)-1,first)==(15,3137)
    state=3137
    ans=Counter()
    for k in range(14,-1,-1):
        j,x=next((j,x) for j,x in coins if state>=x and layers[k]>>(state-x)&1)
        ans[x]+=1
        state-=x
    assert state==0
    print('row7:',len(layers)-1,first,sorted(ans.items()))
    for t in (2**19,2**16,832040,75025):
        print('row7 target:',t, next(k for k,r in enumerate(layers) if r>>t&1))

def exact57(N):
    p,d=29,57
    assert 0<=N<comb(d+p,d)
    Cns=[(1,29)]
    j=1
    while comb(d+j,d)<=N:
        v=comb(d+j,d)
        assert v%p==0
        Cns.append((v//p,1))
        j+=1

    @lru_cache(None)
    def best(i,R):
        if i==0:
            return (29*R,R)
        v=Cns[i][0]
        w=Cns[i-1][0]
        t,r=divmod(R,v)
        ans,k=t+best(i-1,r)[0],t
        for m in range(t-1,-1,-1):
            now=R-m*v
            # For i=1 every unit of R costs 29; the weaker bound is still safe.
            if m+(now+w-1)//w>=ans:
                break
            val=m+best(i-1,now)[0]
            if val<ans:
                ans,k=val,m
        return ans,k

    q,r=divmod(N,p)
    k=r+best(len(Cns)-1,q)[0]
    ans=Counter({1:r})
    for i in range(len(Cns)-1,0,-1):
        v,_=Cns[i]
        f=best(i,q)[1];q-=f*v
        if f:ans[v*p]=f
    ans[1]+=p*q
    assert sum(ans.values())==k and sum(c*f for c,f in ans.items())==N
    return k,sorted(ans.items()),best.cache_info().currsize

if __name__=='__main__':
    packets()
    dyadic()
    row7()
    for N,k in [(608056861,146),(94102997465729885,169),(2**29,53),(102334155,79),(63245986,40)]:
        out=exact57(N)
        assert out[0]==k
        print('row57:',N,out)
