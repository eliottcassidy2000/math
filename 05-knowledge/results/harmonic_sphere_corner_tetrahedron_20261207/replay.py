from fractions import Fraction as F
from math import comb,isqrt
from itertools import product

def mob(t):
    if t is None:return F(-1)
    if t==-1:return None
    return (1-t)/(1+t)
def normpoint(t):
    if t is None:return F(-1),F(0)
    return (1-t*t)/(1+t*t),2*t/(1+t*t)
def plus(t,u):
    if t is None and u is None:return F(0)
    if t is None:return None if u==0 else -1/u
    if u is None:return None if t==0 else -1/t
    return None if t*u==1 else (t+u)/(1-t*u)
ts=[None,F(0),F(1),F(-1),F(1,2),F(2,3),F(-3,2)]
for t in ts:
    x,y=normpoint(t)
    assert x*x+y*y==1 and normpoint(mob(t))==(y,x)
    for u in ts:
        a,b=normpoint(u)
        assert normpoint(plus(t,u))==(x*a-y*b,x*b+y*a)
assert normpoint(F(1,2))==(F(3,5),F(4,5))
assert normpoint(mob(F(1,2)))==(F(4,5),F(3,5))
assert all(mob(mob(t))==t for t in ts)
# The harmonic projective frame: columns infinity, 0, 1, -1.
def ch(x,p):
    x%=p
    assert x
    return 1 if pow(x,(p-1)//2,p)==1 else -1
def prime(x):return x>1 and all(x%d for d in range(2,isqrt(x)+1))
cols=[(1,0),(0,1),(1,1),(-1,1)]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def square(A):return tuple(tuple(sum(A[i][k]*A[k][j] for k in range(2)) for j in range(2)) for i in range(2))
J=((0,-1),(1,0));L=((-1,1),(1,1))
assert square(J)==((-1,0),(0,-1)) and square(L)==((2,0),(0,2))
for p in range(3,500,4):
    if not prime(p):continue
    def arc(i,j):return ch(det(cols[i],cols[j]),p)>0
    assert all(arc(0,j) for j in [1,2,3])
    assert arc(2,1) and arc(1,3)
    assert arc(3,2)==(p%8==3)
    assert ch(-2,p)==(1 if p%8==3 else -1)
# All pair sums/differences along the exceptional slopes at infinity.
for a in [F(1,10),F(1,100),F(1,1000)]:
    for k in [F(-2),F(0),F(3,2)]:
        up=-1+k*a; um=1+k*a
        assert 1/a+1/(a*up)==k/up
        assert 1/a-1/(a*um)==k/um
# All conductor-opposition channels, with exact first nonlinearity.
def C(n,f,g):return ((f+g)**n-(f-g)**n-(-f+g)**n+(-f-g)**n)/4
for f,g in product(map(F,[-2,-1,0,1,2,3]),repeat=2):
    s,z=f*f+g*g,f*g
    assert [C(n,f,g) for n in [2,4,6]]==[2*z,4*s*z,6*s*s*z+8*z**3]
    for m in range(1,9):
        assert C(2*m,f,g)==sum(comb(m,j)*s**(m-j)*(2*z)**j for j in range(1,m+1,2))
# Formal three-term expansion of the fruit branch z=1, w=-(1+x+y)/k.
def mul(A,B):
    return [sum(A[j]*B[i-j] for j in range(i+1)) for i in range(4)]
for k in [4,7,14,20]:
    x=[0,1,0,0]
    y=[0,-1,1-k,-(k-1)**2]
    z=[1,0,0,0]
    w=[-F(x[i]+y[i]+z[i],k) for i in range(4)]
    from itertools import combinations
    assert not any(sum(mul(mul(a,b),c)[i] for a,b,c in combinations([x,y,z,w],3)) for i in range(4))
print("harmonic ports, quotient lifts, plus/minus jets, Gaussian composition, Walsh signs, and fruit jet checks passed")
