from itertools import combinations
from functools import cache

def H(A):
    n=len(A);full=(1<<n)-1
    @cache
    def f(S,i):
        if not S:return 1
        q=A[i]&S;r=0
        while q:
            b=q&-q;q-=b
            r+=f(S^b,b.bit_length()-1)
        return r
    return sum(f(full^(1<<i),i) for i in range(n))

def cp(A):
    n=len(A);adj=[[i for i in range(n) if a>>i&1] for a in A]
    P=[[int(i==j) for j in range(n)] for i in range(n)];tr=[0];c=[1]
    for k in range(1,n+1):
        P=[[sum(P[j][l] for j in r) for l in range(n)] for r in adj]
        tr.append(sum(P[i][i] for i in range(n)))
        z=-sum(c[k-j]*tr[j] for j in range(1,k+1))
        if z%k:raise AssertionError
        c.append(z//k)
    return tuple(c)

def A7(m,n=7):
    E=[(i,j) for i,j in combinations(range(n),2) if j>i+1]
    A=[0]*n
    for i in range(n-1):A[i]|=1<<(i+1)
    for z,(i,j) in enumerate(E):
        if m>>z&1:A[j]|=1<<i
        else:A[i]|=1<<j
    return tuple(A)

def flip(A,u,v):
    B=list(A);B[u]^=1<<v;B[v]^=1<<u;return tuple(B)

def cls(n):
    E=[(i,j) for i,j in combinations(range(n),2) if j>i+1]
    def paths(A):
        def go(S,p):
            if not S:
                yield sum(((A[p[j]]>>p[i])&1)<<k for k,(i,j) in enumerate(E));return
            q=A[p[-1]]&S
            while q:
                b=q&-q;q-=b;yield from go(S-b,p+(b.bit_length()-1,))
        for i in range(n):yield from go(((1<<n)-1)^(1<<i),(i,))
    seen=set()
    for m in range(1<<len(E)):
        if m in seen:continue
        A=A7(m,n);h=0
        for p in paths(A):seen.add(p);h+=1
        yield m,A,h
def check(x):
    if not x:raise AssertionError('failed')
def incidence(q):
    pts=[(x,y) for x in range(q) for y in range(q)]
    return [{(a,(y-a*x)%q) for a in range(q)} for x,y in pts]
def comp(q,s):
    N=q*q; M=incidence(q)
    G=[set() for _ in range(2*N)]
    for x,r in enumerate(M):
        for a,b in r:
            y=N+a*q+b
            G[x].add(y);G[y].add(x)
    for i in range(q):
        for j in range(q):
            for off,d in ((0,s),(N,3*s%5)):
                u=off+q*i+j
                for dv in (-d,d):G[u].add(off+q*i+(j+dv)%q)
    return G
def witness():
    P=(1,0,0,-9,-13,-17,-10,-2)
    samples=[(67,A7(89)),(73,flip(A7(89),4,5)),(79,A7(329)),(91,A7(209))]
    for h,A in samples:
        check(H(A)==h and cp(A)==P)
        print('same characteristic polynomial',h,A)
def main():
    from fractions import Fraction
    from math import gcd
    for q in (3,5,7,9,15,21):
        B=incidence(q);m=q*q
        tr=sum(len(B[i]&B[j])**2 for i in range(m) for j in range(m))
        base=m*(2*q*q-q)
        check((tr==base)==all(gcd(i,q)==1 for i in range(1,q)))
        print('incidence Gram excess',q,tr-base)
    for i in (1,2):
        A=comp(5,i);check(all(len(r)==7 for r in A))
        check(all(len(A[u]&A[v])+(v in A[u])==1 for v in range(50) for u in range(v)))
    for q in range(9,41):
        check(q>Fraction(15,2)+Fraction(q*q,65))
    check(5==Fraction(5,2)+Fraction(25,10))
    witness()
    # The fast run enumerates all rooted charts through seven.
    # Pass 8 to replay the order-eight boundary as well.
    import sys
    upto=int(sys.argv[1]) if len(sys.argv)>1 else 7
    for n in range(1,upto+1):
        num=near=0
        for m,A,h in cls(n):
            if h!=67:continue
            num+=1;p=cp(A)
            for i,j in combinations(range(n),2):
                B=flip(A,i,j);g=H(B)
                if g in (65,69):
                    near+=1
                    check(cp(B)!=p)
        print('height 67 classes / unit neighbors / cospectral unit neighbors:',n,num,near,0,flush=True)
if __name__=='__main__':main()
