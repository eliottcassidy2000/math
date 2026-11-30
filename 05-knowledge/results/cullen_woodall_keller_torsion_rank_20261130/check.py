from fractions import Fraction as Q
from math import gcd, lcm, isqrt

def alpoge(x,y,z):
    u=1+x*y
    return (u**3*z+y*y*u*(4+3*x*y),
            y+3*x*u*u*z+3*x*y*y*(4+3*x*y),
            2*x-3*x*x*y-x**3*z)

for d in [1,7,65,455,87636486]:
    A=-d*d
    X=Q(A)+Q(4,3)
    Y=Q(A,3)+Q(4,27)
    for u in [-d,0,d]:
        w=Q(u)+Q(2,3)
        assert w**3-2*w*w+X*w-2*Y==0
        gamma=(3*w*w-4*w+X)/2
        assert gamma
        x,y=1/gamma,w-gamma
        z=(2-3*x*y-gamma)/(x*x)
        assert alpoge(x,y,z)==(Y,X,1)
print('15 rational fibre lifts verified directly in the Alpoge polynomial')

for d,x,y in [(7,25,120),(65,-25,300),(65,-16,252),(455,-441,2352)]:
    assert y*y == x*x*x-d*d*x and (64*d**6)%(y*y)!=0
print('four explicit non-torsion witnesses checked')

def sf(a):
    ans=-1 if a<0 else 1
    a=abs(a)
    p=2
    while p*p<=a:
        while a%(p*p)==0: a//=p*p
        p+=1
    return ans*a

d=65
tor=[(1,1,1),(-1,-d,d),(d,2,2*d),(-d,-2*d,2)]
r=(-1,-10,10)
s=(-1,-1,1)
for x,t in [(-25,r),(-16,s)]:
    assert tuple(map(sf,(x,x-d,x+d)))==t
assert all(t not in tor for t in [r,s,tuple(sf(a*b) for a,b in zip(r,s))])
assert all(t!=(1,1,1) for t in tor[1:])
print('two independent mod-torsion Kummer classes on the 65 twist checked')

def crt_pair(a,m,b,n):
    return (a + m*((b-a)*pow(m,-1,n)%n))%(m*n)

for p,q in [(5,7),(11,13),(17,19),(29,31),(59,61),(101,103)]:
    L=lcm(p-1,q-1)
    r=crt_pair(0,L,-1,p)
    r=crt_pair(r,L*p,1,q)
    hp=((-1+p-r*pow(2,r,p*p))//p)*pow(L*q*pow(2,r,p),-1,p)%p
    hq=((1+q-r*pow(2,r,q*q))//q)*pow(L*p*pow(2,r,q),-1,q)%q
    n=r+L*p*q*crt_pair(hp,p,hq,q)
    assert (n*pow(2,n,p*p)+1)%(p*p)==p
    assert (n*pow(2,n,q*q)-1)%(q*q)==q
print('6 two-prime CRT clock lifts checked by modular exponentiation')

for p in [5,7,11,13,17,19,23,29,31]:
    counts={0:0,1:0,3:0}
    for a in range(p):
        for b in range(p):
            if (4*a**3+27*b*b)%p==0: continue
            roots=sum((x*x*x+a*x+b)%p==0 for x in range(p))
            pts=1+sum((y*y-x*x*x-a*x-b)%p==0 for x in range(p) for y in range(p))
            assert (pts%2)==int(roots==0)
            D=(-4*a**3-27*b*b)%p
            assert (pow(D,(p-1)//2,p)==p-1)==(roots==1)
            counts[roots]+=1
    assert counts=={0:(p*p-1)//3,1:(p*p-p)//2,3:(p-1)*(p-2)//6}
print('9 complete finite-field 2-torsion/factorization censuses checked')
