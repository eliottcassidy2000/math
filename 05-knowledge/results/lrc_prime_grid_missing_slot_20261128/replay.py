from fractions import Fraction as Q
from itertools import product
from math import gcd

def distance(x):
    x %= 1
    return min(x,1-x)
def first_pass(p,a,D,ss):
    rs=[a*s % p for s in ss]
    rho=Q(1,p+1)
    shifts=[Q(r,p)+s*rho/D for s,r in zip(ss,rs)]
    exact=all(rho<=x<=1-rho for x in shifts)
    assert exact==all(p*s<=((p+1)*(p-r)-p)*D for s,r in zip(ss,rs))
    if exact:
        t=Q(a,p)+rho/D
        assert min(distance(v*t) for v in (D,*ss))==rho
    return exact

n=0
for p in (3,5,7):
    for lift in product(range(3),repeat=p-1):
        S=[i+p*k for i,k in enumerate(lift,1)]
        for D in (p,2*p,3*p,4*p):
            for a in range(1,p):
                first_pass(p,a,D,S);n+=1
            if D>=p*min(S) and (p+2)*D>=p*max(S):
                assert first_pass(p, -pow(min(S),-1,p)%p,D,S)
examples=[(5,10,[2,3,4,11],Q(5,12)),(13,26,list(range(2,13))+[27],Q(13,28)),
          (13,26,list(range(2,13))+[14],Q(13,28))]
for p,D,S,want in examples:
    a=-pow(min(S),-1,p)%p
    assert first_pass(p,a,D,S)
    assert Q(a,p)+Q(1,(p+1)*D)==want
    assert gcd(D,*S)==1
    assert len({v%(p+1) for v in [0,D,*S]})<p+1
for k in range(100):
    S=list(range(2,13))+[14+182*k]
    D=26+182*k
    assert first_pass(13,6,D,S)
    assert S[-1]%14==0 and gcd(D,*S)==1
print(f"{n} grid checks and 100 primitive covering witnesses passed.")
