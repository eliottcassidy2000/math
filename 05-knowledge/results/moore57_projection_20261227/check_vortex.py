"""Finite checks for VORTEX.md using integer and rational arithmetic."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import gcd


def mat(a,b,c,d):
    return ((a,b),(c,d))


def mul(U,V):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*V))
                 for row in U)


def scale(c,U):
    return tuple(tuple(c*x for x in row) for row in U)


def reduce(U,m):
    return tuple(tuple(x.numerator*pow(x.denominator,-1,m)%m for x in row) for row in U)


def det(A):
    (a,b),(c,d)=A
    return a*d-b*c


def inverse(A):
    (a,b),(c,d)=A
    return scale(Q(1,det(A)),mat(d,-b,-c,a))


def power(A,n):
    R=mat(1,0,0,1)
    for _ in range(n):
        R=mul(R,A)
    return R


def digit(a,b):
    return (a+3*b)%9


for a,b in product([-1,0,1],repeat=2):
    assert digit(a,b+a)==4*digit(a,b)%9
    assert digit(a,b-a)==7*digit(a,b)%9
    assert digit(-a,a-b)==2*digit(a,b)%9
assert len({digit(a,b) for a,b in product([-1,0,1],repeat=2)})==9

I=mat(1,0,0,1)
S=scale(Q(1,8),mat(17,-225,-1,17))
F=mat(0,1,1,1)
C=mat(1,-2,1,0)
D=mat(Q(3,2),0,0,Q(2,3))
G=mul(D,C)
T=mul(mul(C,power(F,2)),inverse(C))
assert T==scale(Q(1,2),mat(3,-5,-1,3))
assert det(S)==det(T)==det(D)==1
assert reduce(S,9)==mat(1,0,1,1)
assert reduce(inverse(S),9)==mat(1,0,8,1)
assert reduce(scale(-1,inverse(S)),3)==mat(2,0,1,2)
S3=power(S,3)
assert scale(128,S3)==mat(4097,-61425,-273,4097)
assert reduce(S3,63)==mat(1,0,21,1)
assert reduce(power(S,9),63)==I
A=scale(128,mat(S3[0][0]-1,S3[0][1],S3[1][0],S3[1][1]-1))
e=gcd(*(int(x) for r in A for x in r))
assert e==21 and abs(det(A))==256*63**2
print('vortex cube mod 63',reduce(S3,63),'odd Smith factors',e,63**2//e)

B=mul(mul(G,power(F,2)),inverse(G))
assert reduce(S3,71)==reduce(B,71)
assert gcd(3905,2201)==71
assert reduce(S,71)==reduce(mul(mul(G,power(F,24)),inverse(G)),71)
assert reduce(power(S,35),71)==I
assert 4**35%(71*71)==1+2*71
assert next(i for i in range(1,36) if pow(4,i,71)==1)==35
assert next(i for i in range(1,36) if pow(2,i,71)==1)==35
print('S cubed and conjugated F squared mod 71',reduce(B,71))
print('S mod 71',reduce(S,71),'first return at 35, scalar quotient',2)
for h,y in ((15,9),(-15,-8)):
    assert (1-32*h-2*y)%71==0 and (y*y-1-y)%71==0
    assert (S3[1][0]*h+S3[1][1]-y*y).numerator%71==0
    M=reduce(power(S,35),71*71)
    assert ((M[1][0]*h+M[1][1]-1)//71+38*h)%71==0
for b in range(1,72):
    assert all((a*pow(b,-1,71))%71 not in (0,1) for a in range(1,b) if b!=71)
assert pow(72,-1,71)==1

# The next test uses the 50-vertex Moore graph to retain six slots per branch.
def graph():
    V=list(product(range(2),range(5),range(5)))
    nb={v:set() for v in V}
    for a,x,y in V:
        u=(a,x,y)
        nb[u].update((a,x,(y+d)%5) for d in (a+1,-a-1))
        if a==0:
            for m in range(5):
                v=(1,m,(x*m+y)%5)
                nb[u].add(v)
                nb[v].add(u)
    root=V[0]
    leaves=[sorted(nb[u]-{root}) for u in sorted(nb[root])]
    assert len(leaves)==7 and len(set(sum(leaves,[])))==42
    return nb,leaves


def zero(n):
    return [[0]*n for i in range(n)]


def contrast_ok(X,n):
    Z=mul(X,X)
    for i,row in enumerate(X):
        for j in range(0,len(row),n):
            H={(Z[i][k]+row[k]-n*int(i==k))%71 for k in range(j,j+n)}
            if len(H)>1:
                return False
    return True


def directions(X,n):
    for a in range(0,len(X),n):
        for b in range(0,len(X),n):
            if a==b:
                continue
            for i,j in combinations(range(b,b+n),2):
                if sum((X[k][i]-X[k][j])%71!=0 for k in range(a,a+n))!=2:
                    return False
    return True


nb,branches=graph()
V=sum(branches,[])
X=[[int(v in nb[u]) for v in V] for u in V]
assert contrast_ok(X,6) and directions(X,6)
Z=mul(X,X)
assert all(Z[i][j]+X[i][j]==6*int(i==j)+int(i//6!=j//6)
           for i,j in product(range(42),repeat=2))
print('degree 7 control passed, 42 oriented blocks and 630 root directions')
Y=[row[:] for row in X]
for i,j in product(range(30,36),range(36,42)):
    Y[i][j]=Y[j][i]=17*Y[i][j]
assert directions(Y,6) and not contrast_ok(Y,6)
# A rational Householder reflection preserves constants and the contrast equation.
# Its reduction destroys at least one root direction.
u=[1,1,-1,-1,0,0]+[0]*36
U=[[int(i==j)-36*u[i]*u[j] for j in range(42)] for i in range(42)]
Z=reduce(mul(mul(U,X),U),71)
assert contrast_ok(Z,6) and not directions(Z,6)
print('hostile cases: one rescaled block loses the equation, reflection loses directions')

# All degree values used in the final parity contradiction.
pairs=[(a,b,a+b-1-2*c) for a,b in product([0,28],repeat=2)
       for c in range(56)]
assert not any(k in (0,28) for a,b,k in pairs)
print('negative-edge counts excluded by parity')

# One anchored branch. The only alternative scalar pattern actually passes.
def entry(i,j):
    if not i or not j or i==j:
        return 1
    return 8 if (i<=28)==(j<=28) else 10


B=[[entry(i,j) for j in range(57)] for i in range(57)]
B2=mul(B,B)
assert all((B2[i][j]-B[i][j]-56*int(i==j))%71==0 for i,j in product(range(57),repeat=2))
assert [u for u in range(58) if (15*u-456)%71==0] == [2]
assert [n for n in range(56) if (551-2*n)%71==0] == [27]
print('one anchor, sign classes of size 28, gains 1, 8, 10 satisfy the contrast equation')
