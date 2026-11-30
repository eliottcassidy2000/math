from math import gcd
from itertools import combinations, product
import sympy as S

for p,order in [(5,4),(53,52)]:
    assert next(k for k in range(1,p) if pow(2,k,p)==1)==order
    assert (pow(2,order,p*p)-1)%p==0 and pow(2,order,p*p)!=1
for a in range(48):
    def word(x):
        out=[]
        for j in range(4):
            z=x%2;out.append(z);x=((3 if z else 1)*x+z)//2
        return out,x
    w,u=word(a);w2,u2=word(a+12720)
    assert w==w2 and u2-u==3**sum(w)*795
assert ((3*5+1)//16,(3*12725+1)//32)==(1,1193)
assert all((1193-1)%p for p in (5,53))
for p in (5,53):
    pts=[(a,1) for a in range(p)]+[(1,0)]
    for (u,v),k,l in product(pts,range(2,9),range(2,9)):
        A=(3*u+v,pow(2,k,p)*v);B=(3*u+v,pow(2,l,p)*v)
        assert ((A[0]*B[1]-A[1]*B[0])%p==0)==((pow(2,k,p)==pow(2,l,p)) or (v*(3*u+v))%p==0)
print("48 synchronized clocks and every projective residue at 5 and 53 on valuation clocks 2..8 checked.")
a,b,x,y,d=S.symbols("a b x y d")
features=lambda x,y:[1,x,y,x*x+y*y]
mat=S.Matrix([features(a,0),features(b,0),features(a,1),features(a,2)])
assert S.expand(mat.det()-2*(b-a))==0
herm=mat.copy();herm[1,:]=S.Matrix([[0,1,0,a+b]])
assert herm.det()==2
print("Ordinary stress sample determinant 2(b-a); divided-difference determinant 2.")
H=12
V=[(a,b) for b in range(1,H+1) for a in range(-H,H+1) if gcd(a,b)==1]+[(1,0)]
P=[(a,b) for a,b in combinations(V,2) if (a[0]*b[1]-a[1]*b[0])%265==0]
assert P==[((-12,11),(11,12)),((12,11),(-11,12))]
D=x**12-33*x**8-33*x**4+1
for z in (-1,1):
    p=13
    F=S.Poly(D*(132*x*x+z*23*x-132),x,modulus=p)
    assert F.degree()==14 and S.gcd(F,F.diff()).degree()==0
    C=F**6
    W=S.Matrix(6,6,lambda i,j:C.nth((i+1)*p-j-1))
    tr=-sum((t if t!=p-1 else -1) for a in range(p) for t in [pow((a**3-36*a)%p,(p-1)//2,p)])
    assert tr==-6
    assert [int((W-s*tr*S.eye(6)).det())%p for s in (1,-1)]==[1,1]
print("Exactly two split pairs at height <= 12 after mod 265; both fail the p=13 screen.")
