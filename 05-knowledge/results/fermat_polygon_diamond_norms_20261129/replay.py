"""Construct rational diamond seams by the Euclidean norm in Z[sqrt(3)]."""
from fractions import Fraction as F
from math import isqrt

def norm(z):
    a,b=z;return a*a-3*b*b

def mul(x,y):
    a,b=x;c,e=y
    return a*c+3*b*e,a*e+b*c

def gcd(x,y):
    while y!=(0,0):
        a,b=x;c,e=y;d=norm(y)
        q=(round(F(a*c-3*b*e,d)),round(F(b*c-a*e,d)))
        z=mul(q,y)
        w=(a-z[0],b-z[1])
        assert abs(norm(w))<abs(d)
        x,y=y,w
    return x

def factors(d):
    p=2
    while p*p<=d:
        e=0
        while d%p==0:d//=p;e+=1
        if e:yield p,e
        p+=1
    if d>1:yield d,1

def allowed(d):
    fac=list(factors(d));assert all(e==1 for p,e in fac)
    if any(p>=5 and p%12 not in (1,11) for p,e in fac):return False
    return (d//3)%3==1 if d%3==0 else d%3==2

def seam(d):
    if not allowed(d):return None
    r=(1,0)
    for p,e in factors(d):
        if p==2:z=(1,1)
        elif p==3:z=(0,1)
        else:
            x=next(a for a in range(p) if (a*a-3)%p==0)
            z=gcd((p,0),(x,1))
            assert abs(norm(z))==p
        r=mul(r,z)
    assert norm(r)==-d
    if r[0]==0:r=mul(r,(2,1))
    x,y=r
    rho,s=F(2*abs(x),abs(y)),F(2,abs(y))
    assert 0<rho*rho<12 and rho*rho+d*s*s==12
    return rho,s

def squarefree(d):
    prod=1
    for p,e in factors(d):
        if e&1:prod*=p
    return prod

if __name__=='__main__':
    hits=0
    for d in range(1,3001):
        if squarefree(d)==d and seam(d):hits+=1
    print("Constructed",hits,"admissible squareclasses through 3000")
    for den in range(1,101):
        for a in range(1,isqrt(12*den*den-1)+1):
            d=squarefree(12*den*den-a*a)
            assert allowed(d)
    Fp=[3,5,17,257,65537]
    assert [seam(p) for p in Fp]==[(F(3),F(1)),None,None,None,None]
    for p in Fp[1:]:
        b=isqrt(p-1);assert b*b==p-1
        print(p,"rational squared seam",F(12,p+1),
              "and primitive right triangle",(p-2,2*b,p))
    print("example rational lengths:",{d:seam(d) for d in (1,2,3,5,6,7,11,13,22,23,26,33)})
