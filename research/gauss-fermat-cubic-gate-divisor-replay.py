import json
from pathlib import Path
from math import gcd, prod
C=json.loads(Path(__file__).with_name("gauss-fermat-cubic-gate-divisor-certificate.json").read_text())
verified={2}
def prime(p):
    if p in verified:return
    a,f=C["pratt"][str(p)]
    f={int(q):e for q,e in f.items()}
    if prod(q**e for q,e in f.items())!=p-1:raise ValueError("p-1")
    for q in f:prime(q)
    if pow(a,p-1,p)!=1 or any(gcd(pow(a,(p-1)//q,p)-1,p)!=1 for q in f):raise ValueError("order")
    verified.add(p)
def factors(table,k,N):
    f={int(p):e for p,e in C[table][str(k)].items()}
    for p in f:prime(p)
    if prod(p**e for p,e in f.items())!=N:raise ValueError("factorization")
    return f
def divisors(f):
    d=[1]
    for p,e in f.items():d=[v*p**j for v in d for j in range(e+1)]
    return sorted(d)
B=1<<40;counts=[];hits=[];rec=[]
for r in range(3,19,3):
    a=1<<r;ps=[p for p in factors("scale_factors",r,a*a+27) if p>3 and p%3==1 and pow(2,(p-1)//3,p)!=1]
    v=[]
    for j in range(2*r//3+1,40-1-4*r//3+1):
        X=1<<(3*j)
        for s in divisors(factors("factors",j,X+1)):
            if (s+1)*(1<<(2*r//3))>1<<j:break
            b=(X+1)//s-a*a*s*(s+1)
            if b<7 or b>B or b%3!=1 or not any((b+9)%p==0 for p in ps):continue
            v.append((b,s,3*j));T=a*X;D=T**4+a*T**3+b*T*T-a*T+1;n=3*j+r+1
            g=gcd(D,pow(2,1<<n,D)+1)
            if g>1:hits.append((r,b,s,3*j,g))
    counts.append((r,ps,len(v)));rec.extend((r,*t) for t in v)
if [t[2] for t in counts]!=[13,7,6,0,2,0] or hits:raise ValueError((counts,hits))
print(counts);print(rec);print("verified primes",len(verified),"no positive-alias Fermat gcds")
