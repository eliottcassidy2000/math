"""Exact rational arithmetic for the unit hinge and unequal-center certificates."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt

def T(n):return n*(n+1)*(n+2)//6

def solve(N,e):
    n=0
    while 2*T(n)+2*T(n+e)<=N:
        m=n+e;k=n+1
        R=N-2*T(n)-2*T(m)
        t=0
        while T(t)<=R:
            S=R-T(t)
            for b in range(min(m,isqrt(S//(m+1)))+1):
                M=S-(m+1)*b*b
                if M%k:continue
                a=isqrt(M//k)
                if a<=n and k*a*a==M:
                    return (n-a,n+a,m-b,m+b,t)
            t+=1
        n+=1

def arithmetic():
    for n in range(5,30):
        k=n+1
        for e in range(6):
            for t in range(5):
                base=2*T(n)+2*T(n+e)+25*k+T(t)
                assert [sum(T(i) for i in (n-a,n+a,n+e-b,n+e+b,t))-base
                        for a,b in ((5,0),(4,3),(3,4),(0,5))]==[0,9*e,16*e,25*e]
    for N,e in ((27,2),(33,1),(343867,0)):
        out=solve(N,e);assert sum(map(T,out))==N
        assert not any(solve(N,d) for d in range(e))
        print('Pollock target',N,'centres gap',e,'indices',out)

# Basis 1, sqrt(3), sqrt(11), sqrt(33), encoded by two bits.
def f(x):return (Q(x),Q(0),Q(0),Q(0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,x):return tuple(t*x for t in a)
def mul(a,b):
    c=[0]*4
    for i,j in product(range(4),repeat=2):
        both=i&j
        c[i^j]+=a[i]*b[j]*(3 if both&1 else 1)*(11 if both&2 else 1)
    return tuple(c)
root3=(0,1,0,0);root11=(0,0,1,0)

def plus(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def times(a,t):return tuple(scale(x,t) for x in a)
def J(a):return (scale(a[1],-1),a[0])
def ringtimes(a,t):return tuple(mul(x,t) for x in a)

def norm2(a):return add(mul(a[0],a[0]),mul(a[1],a[1]))

def hinge(a,b,c):
    assert a*a+b*b==c*c
    u=times((scale(root3,a),scale(root3,b)),Q(1,c))
    v=times(plus(times(u,5),ringtimes(J(u),root11)),Q(1,6))
    def diamond(x):
        z=ringtimes(J(x),scale(root3,Q(1,3)))
        return [times(plus(x,times(z,s)),Q(1,2)) for s in (-1,1)]
    P=[(f(0),f(0)),u,v]+diamond(u)+diamond(v)
    assert len(set(P))==7
    edges={(i,j) for i,j in combinations(range(7),2)
           if norm2(plus(P[i],times(P[j],-1)))==f(1)}
    assert edges=={(0,3),(0,4),(1,3),(1,4),(3,4),(0,5),(0,6),(2,5),(2,6),(5,6),(1,2)}
    colors=lambda k: sum(all(w[i]!=w[j] for i,j in edges) for w in product(range(k),repeat=7))
    assert colors(3)==0 and colors(4)>0
    det=add(mul(u[0],v[1]),scale(mul(u[1],v[0]),-1))
    assert det==scale(root11,Q(1,2))
    print('unit hinge: 7 vertices, 11 unit edges, chromatic number 4, determinant sqrt(11)/2')

if __name__=='__main__':
    arithmetic()
    hinge(3,4,5)
