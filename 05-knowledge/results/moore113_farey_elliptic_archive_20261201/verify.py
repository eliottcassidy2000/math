from itertools import combinations
def paths(n,m):
    a=[0]*n
    for k,(i,j) in enumerate(combinations(range(n),2)):
        if m>>k&1:a[j]|=1<<i
        else:a[i]|=1<<j
    h=[[0]*n for s in range(1<<n)]
    for i in range(n):h[1<<i][i]=1
    for s in range(1,(1<<n)-1):
        for i,v in enumerate(h[s]):
            if v:
                R=a[i]&~s
                while R:
                    b=R&-R;R-=b
                    h[s|b][b.bit_length()-1]+=v
    return sum(h[-1])
def head(n):
    E=list(combinations(range(n),2))
    free=[1<<i for i,(u,v) in enumerate(E) if v-u>1]
    raw=[0]
    for bit in free:raw += [x+bit for x in raw]
    return E,[(m,paths(n,m)) for m in raw]
from math import isqrt,gcd
from collections import deque,Counter
from itertools import product
from fractions import Fraction


def prime(n):
    return n>=2 and all(n%k for k in range(2,isqrt(n)+1))


def graph(V,f):
    return [{j for j,v in enumerate(V) if i!=j and f(u,v)} for i,u in enumerate(V)]


def pair_trade(G,d):
    for a,b in combinations(range(len(G)),2):
        p=list(range(len(G)));p[a],p[b]=p[b],p[a]
        H=[{p[w] for w in G[p[u]]} for u in range(len(G))]
        F={e for u,N in enumerate(G) for v in N^H[u] if u<v for e in [(u,v)]}
        outside={v for u,v in F if u in (a,b) and v not in (a,b)}
        outside|={u for u,v in F if v in (a,b) and u not in (a,b)}
        assert len(outside)==2*d-2
        assert F=={tuple(sorted((u,v))) for u in (a,b) for v in outside}
        assert sum(v in G[u] for u,v in F)==2*d-2
        adj=int(b in G[a]);rho=isqrt(4*d-3)
        m=(rho-1)//2
        w=Fraction(m+1-adj,rho)
        assert w in (Fraction(m,rho),Fraction(m+1,rho))
        assert 1-4*w*(1-w)==Fraction(1,rho*rho)


def arithmetic():
    P=[i for i in range(2,114) if prime(i)]
    O={2,3,5,7,11,13,17,19,23,29,31,41,47,59,71}
    assert P[-1]==113 and len(P)==30 and len(O&set(P))==len(set(P)-O)==15
    assert all(2*len(O&set(P[:i]))>i for i in range(1,30))
    E={(a,b) for a,b in combinations(P,2) if isqrt(a+b)**2==a+b}
    assert sorted(a for a,b in E if b==113)==[31,83]
    assert Counter(sum(v in O for v in e) for e in E)=={2:14,1:11,0:5}
    old=graph(P[:-1],lambda a,b:isqrt(a+b)**2==a+b)
    u,v=P.index(31),P.index(83)
    q=deque([(u,0)]);seen={u}
    while q:
        a,k=q.popleft()
        if a==v:break
        for b in old[a]-seen:seen.add(b);q.append((b,k+1))
    assert k==6
    assert [(x,isqrt(x+113)) for x in range(1,113) if isqrt(x+113)**2==x+113]==[(8,11),(31,12),(56,13),(83,14),(112,15)]
    assert pow(2,7,113)==15 and pow(2,14,113)==112
    assert next(i for i in range(1,113) if pow(2,i,113)==1)==28
    assert (1+2**14)==113*145
    assert 113**2-97**2==127**2-113**2==3360
    assert (127-97,127+97,2*113)==(30,224,226)
    assert [(15*t,(225-t*t)//2,(225+t*t)//2) for t in range(1,15,2) if gcd(t,15)==1]==[(15,112,113),(105,88,137),(165,52,173),(195,28,197)]
    def tau(n):
        t=0
        while n!=1:
            t+=1
            n=n//2 if n%2==0 else 3*n+1
        return t
    assert [tau(n) for n in (27,54,108,216,112,113)]==[111,112,113,114,20,12]
    assert [next(n for n in range(1,217) if tau(n)==t) for t in [111,112,113]]==[27,54,108]


def main():
    P=graph(list(combinations(range(5),2)),lambda u,v:not set(u)&set(v))
    H=graph(list(product(range(2),range(5),range(5))),lambda x,y:
        (x[1]==y[1] and (y[2]-x[2])%5 in (x[0]+1,4-x[0])) if x[0]==y[0]
        else ((y[2]-x[2] if x[0]==0 else x[2]-y[2])-x[1]*y[1])%5==0)
    for G,d in [(P,3),(H,7)]:
        assert all(int(v in G[u])+len(G[u]&G[v])==1 for u,v in combinations(range(len(G)),2))
        pair_trade(G,d)
    arithmetic()
    E,counts=head(7)
    M=[m for m,v in counts if v==113]
    assert len(M)==452 and min(map(int.bit_count,M))==4
    for m in M:
        C=Counter(paths(7,m^(1<<i)) for i in range(21))
        assert C[111]==1 and C[115]==0
    assert paths(7,8484)==113 and paths(7,8500)==111
    assert max(H for m,H in head(6)[1])==45
    for n in range(2,9):
        for mid in product('01',repeat=n-2):
            H,p,b=1,0,0
            for c in ('1',*mid,'0'):
                c=int(c)
                if c==0:H+=p+b
                p=2*p+c;b=c
            assert H!=113
    print('Exact swaps, Gaussian clock, prime births, Collatz steps and four order-seven 113 fibres pass.')


if __name__=='__main__':main()
