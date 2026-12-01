from collections import Counter
from itertools import combinations, product, permutations
from math import isqrt, ceil, prod
from fractions import Fraction

XY = [(2,3),(-4,-3),(1,-1),(1,4),(2,1),(4,-2),(3,-1)]
ROT = {
 3:[(3,4,5)]*3+[(0,1,2)]*3,
 4:[(3,4,5,6),(3,4,6,5),(3,5,4,6),(0,1,2),(0,1,2),(0,2,1),(0,1,2)]
}

def edges(n):
    return list(product(range(3),range(3,3+n)))
def sign(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def crosses(n):
    out=[]
    for (a,b),(c,d) in combinations(edges(n),2):
        if a!=c and b!=d and sign(XY[a],XY[b],XY[c])*sign(XY[a],XY[b],XY[d])<0 and sign(XY[c],XY[d],XY[a])*sign(XY[c],XY[d],XY[b])<0:
            out.append(((a,b),(c,d)))
    return out

def faces(R):
    todo={(i,j) for i,N in enumerate(R) for j in N}
    out=[]
    while todo:
        a=b=min(todo); f=[]
        while b in todo:
            todo.remove(b)
            x,y=b; f.append(x)
            r=R[y]; b=(y,r[(r.index(x)+1)%len(r)])
        assert a==b
        out.append(f)
    return out

def sig(n,f):
    D=Counter(zip(f,f[1:]+f[:1]))
    return [D[i,j]-D[j,i] for i,j in product((1,2),range(4,3+n))]

def det(A):
    if not A:return 1
    return sum((-1)**j*u*det([x[:j]+x[j+1:] for x in A[1:]]) for j,u in enumerate(A[0]) if u)
def rank(m,Z):
    p=list(range(m))
    def root(k):
        while k!=p[k]:k=p[k]
        return k
    for a,b in Z:
        p[root(a)]=root(b)
    return m-len({root(i) for i in range(m)})

def ordered_parts(m):
    W=[()]
    for i in range(m):
        V=[]
        for w in W:
            for j in range(len(w)):
                V.append(w[:j]+(w[j]+(i,),)+w[j+1:])
            for j in range(len(w)+1):
                V.append(w[:j]+((i,),)+w[j:])
        W=V
    return W

def chamber(n):
    E=edges(n)
    signs=set()
    for W in ordered_parts(n+3):
        r={x:i for i,B in enumerate(W) for x in B}
        signs.add(tuple((r[a]>r[b])-(r[a]<r[b]) for a,b in E))
    return Counter(rank(n+3,[e for e,s in zip(E,w) if not s]) for w in signs)

def chi(n,q):
    return sum(s*prod(q-j for j in range(k))*(q-k)**n for k,s in ((1,1),(2,3),(3,1)))

def main():
    assert all(sign(*p) for p in combinations(XY,3))
    assert crosses(3)==[((1,4),(2,3))]
    assert crosses(4)==[((1,4),(2,3)),((1,6),(2,5))]
    A=(3,3363,6723); L=(1,2113,9406)
    def square(x):return isqrt(x)**2==x
    assert all(square(a+l) for a in A for l in L)
    A=tuple(132**2*a for a in A);L=tuple(132**2*l for l in L)+(211446577,)
    assert all(square(a+l) for a in A for l in L)
    assert all(not square(a+b) for S in (A,L) for a,b in combinations(S,2))
    for n in (3,4):
        F=faces(ROT[n])
        assert sorted(map(len,F))==([6,6,6] if n==3 else [4,4,4,6,6])
        C=[sig(n,f) for f in F]
        assert all(sum(x)==0 for x in zip(*C))
        H=[sig(n,[0,3,1,4]),sig(n,[0,3,1,5])]
        M=C[:-1]+H
        assert abs(det(M))==1
        if n==3:
            def R(x):return (x+1)%3 if x<3 else x
            RH=[sig(n,list(map(R,f))) for f in [[0,3,1,4],[0,3,1,5]]]
            # Row vectors in the cycle basis given by M.
            T=[tuple(Fraction(det(M[:j]+[row]+M[j+1:]),det(M)) for j in range(4)) for row in RH]
            assert [t[-2:] for t in T]==[(-1,1),(-1,0)]
        z=chamber(n)
        v,e=z[0],z[1]
        assert v==(-1)**(3+n)*chi(n,-1)
        assert e==3*n*((-1)**(2+n)*(-1)*sum(prod(-2-j for j in range(k))*(-2-k)**(n-1) for k in (1,2)))
        # Identify chi(1+t) by enough evaluations for its degree.
        c={3:[0,5,-6,-1,6,-3,1],4:[0,-13,23,-2,-17,15,-5,1]}[n]
        assert all(chi(n,t+1)==sum(v*t**i for i,v in enumerate(c)) for t in range(n+4))
        print(n, 'f-vector:',tuple(z[i] for i in range(n+3)), 'genus lower bound:',ceil((e-2*v+4)/4))
    P=list(permutations(range(3)))
    E=[(u,v) for u,v in combinations(P,2) if sum(a!=b for a,b in zip(u,v))==2]
    adj=[(u,v) for u,v in E if abs((D:=[i for i in range(3) if u[i]!=v[i]])[0]-D[1])==1]
    assert len(E)==9 and len(adj)==6 and all(sum(p in e for e in adj)==2 for p in P)

if __name__=='__main__':main()
