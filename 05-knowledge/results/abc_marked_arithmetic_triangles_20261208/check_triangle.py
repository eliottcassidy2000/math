#!/usr/bin/env python3
"""Independent exact checks for the marked-abc notes; optional archive audit."""
from fractions import Fraction
from math import gcd
import sys, tarfile, re, hashlib

def rad(n):
    r=1
    f=2
    while f*f<=n:
        if n%f==0:
            r*=f
            while n%f==0:n//=f
        f+=1
    return r*n

def val(n,p):
    n=abs(n)
    e=0
    while n and n%p==0:n//=p;e+=1
    return e

check=0
local=0
for c in range(2,251):
    for a in range(1,c//2+1):
        b=c-a
        if gcd(a,b)!=1:continue
        ra,rb,rc=map(rad,(a,b,c))
        ea,eb,ec=a//ra,b//rb,c//rc
        # Solve directly by modular inversion, not using the published Bezout implementation.
        u=0 if ra==1 else -ec*pow(rb,-1,ra)%ra
        v=(ec+rb*u)//ra
        A,B=ea*u,eb*v
        C=A+B
        W=a*B-b*A
        assert C%ec==0 and W==ea*eb*ec
        sa,sb,sc=Fraction(A,a),Fraction(B,b),Fraction(C,c)
        assert sa<sc<sb and sb-sa==Fraction(c,ra*rb*rc)
        for p in (2,3,5,7,11,13):
            vals=[val(x,p) for x in (a,b,c)]
            if not max(vals):continue
            gaps=(sb-sc,sc-sa,sb-sa) # opposite the a, b, c slots
            actual=[val(z.numerator,p)-val(z.denominator,p) for z in gaps]
            pred=[j-1 if j else -1 for j in vals]
            assert actual==pred
            local+=1
        check+=1
for k in range(9):
    b=2**(2**k)
    assert val(b*2**k//2,2)-val(b//2,2)==k
print({"primitive_triples":check,"marked_prime_checks":local,"fermat_valuations":9})

if len(sys.argv)>1:
    path=sys.argv[1]
    digest=hashlib.sha256(open(path,'rb').read()).hexdigest()
    with tarfile.open(path) as t:
        items=[m for m in t if m.isfile()]
        assert len(items)==41
        for x in items:
            data=t.extractfile(x).read().decode()
            assert re.search(r'(?m)^theorem statement : Statement := sorry\s*$',data),x.name
            assert len(re.findall(r'\bsorry\b',data))==1,x.name
    print({"statement_files":len(items),"sha256":digest})
