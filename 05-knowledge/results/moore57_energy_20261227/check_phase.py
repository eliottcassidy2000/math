"""Arithmetic of the punctured alphabet and nonnegative spectral certificates."""
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path

P=71
K={pow(57,i,P) for i in range(5)}
assert len(K)==5 and pow(57,5,P)==1 and pow(2,7,P)==pow(3,7,P)==57
def orbit(x):
    return {x*k%P for k in K}

R=2**5*3**7*5**3*7**4*11*13**2*29*41*59*71
def exp(x,n):
    k=0
    while n%x==0:
        k+=1
        n//=x
    return k

print("valuation on 4,2,5,3,7,13")
for n in (R,R//2):
    print([exp(x,n) for x in (4,2,5,3,7,13)])

S=set(range(P))-orbit(1)-orbit(7)-orbit(21)
assert len(S)==56 and {k for k in range(1,P) if {k*x%P for x in S}==S}==K
for sign in [1,-1]:
    for j in range(7):
        row=orbit(sign*3**j)
        print(sign,j,sorted(row),len(S & row))
assert 13*57**3%71==41 and 43 not in orbit(15)
print("valid multiplications by 3",sum(3*x%P in S for x in S))

assert pow(3,11,P)==2
def f(x):
    return (-x)%P if x in K else x

positive=[pow(3,i,P) for i in range(35)]
assert len(set(positive))==35
perm={f(x):f(3*x%P) for x in positive}
perm.update({x:x*pow(57,3,P)%P for x in S if x not in perm})
assert set(perm)==set(perm.values())==S

def apply_power(x,n):
    for _ in range(n):
        x=perm[x]
    return x

assert all(apply_power(x,7)==57*x%P for x in S)
for k,mul_by in [(1,3),(11,2)]:
    count=sum(apply_power(x,k)==mul_by*x%P for x in S)
    assert count==26
    print("seventh root",k,mul_by,count)


for n in [53,57]:
    def admissible(m):
        low=2*max(0,2*m-7*n) if n==53 else 0
        return 15*(2*m)-56*n+2*low<=n*(n-1)
    a=max(m for m in range(comb(n,2)+1) if admissible(m))
    print(n,"maximum allowed internal, failures, slots",a,comb(n,2)-a,3*(comb(n,2)-a))


# A weighted version of the Newton/Descartes certificate in torus_56_moore.py.
# The modified matrix has integral entries after applying the scale factor.
def trace_norm(B,scale):
    cells=Counter(tuple(row) for row in B)
    reps=[B.index(list(row)) for row in cells]
    n=len(cells)
    T=[[(56*row[j]-sum(row))*w for j,w in zip(reps,cells.values())] for row in cells]
    power=T
    c=[1]
    traces=[]
    for k in range(1,n+1):
        traces.append(sum(power[i][i] for i in range(n)))
        z=-sum(c[i]*traces[-1-i] for i in range(k))
        assert z%k==0
        c.append(z//k)
        power=[[sum(a*b for a,b in zip(r,s)) for s in zip(*T)] for r in power]
    den=10000
    def above(m,s):
        translated=[0]*(n+1)
        for j,a in enumerate(c):
            for i in range(n-j+1):
                translated[i]+=a*(s*den)**j*comb(n-j,i)*m**(n-j-i)
        signs=[t>0 for t in translated if t]
        return sum(x!=y for x,y in zip(signs,signs[1:]))
    total=0
    for sign in [1,-1]:
        for rank in range(above(0,sign)):
            lo,hi=0,den*(1+max(sum(map(abs,row)) for row in T))
            assert not above(hi,sign)
            while hi-lo>1:
                mid=(hi+lo)//2
                if above(mid,sign)>rank:
                    lo=mid
                else:
                    hi=mid
            total+=hi
    return F(total,56*den*scale)


def trim(p):
    return p[:-1] if len(p)>1 and not p[-1] else p
def carry(p):
    a,b=(p+(0,0))[1:3]
    return trim((1,a//2+b))
def mul(p):
    return tuple(x+y for x,y in zip(p+(0,),(0,)+p))
def height(p):
    return sum(c<<i for i,c in enumerate(p))

profiles=[]
for line in Path(__file__).with_name("check_six.out").read_text().splitlines():
    if line[:1].isdigit() and len(line.split())==6 and all(w.isdigit() for w in line.split()):
        H,a,b,k,t,r=map(int,line.split())
        profiles.extend([(t,trim(trim((1,a,b))))]*k)
Z=[p for t,p in sorted(profiles)]
assert len(Z)==56
# Sorted representative order within a profile is immaterial, but the order of
# first occurrences determines the identical-row cell indices.
for scalar,weights in [
    (False,[(0,2,20),(0,13,83),(0,17,1),(4,13,2),(5,5,12),(5,13,7),
            (11,13,17),(11,18,25),(12,13,33),(12,15,5),(13,13,93)]),
    (True,[(0,2,21),(0,4,12),(0,10,14),(4,10,1),(10,10,2),(12,12,5)])]:
    def rel(p,q):
        if scalar:
            return height(q) in (height(mul(p)),height(carry(p)))
        return q in (mul(p),carry(p))
    A=[tuple(int(rel(p,q) or rel(q,p)) for q in Z) for p in Z]
    cells=list(dict.fromkeys(A))
    assert len(cells)==(17 if scalar else 19)
    assert sum(map(sum,A))==(415 if scalar else 257)
    ids=[cells.index(r) for r in A]
    extra={tuple(sorted((i,j))):t for i,j,t in weights}
    B=[[100*A[i][j]+extra.get(tuple(sorted((a,b))),0)
        for j,b in enumerate(ids)] for i,a in enumerate(ids)]
    norm=trace_norm(B,100)
    bound=(F(113,11200)*sum(map(sum,B))-F(sum(B[i][i] for i in range(56)),200)+F(15,2)*norm)/56
    print("heights" if scalar else "polynomials","norm",norm,"mean bound",bound,
          "total at most",int(bound*1596))
    assert bound < F(15348 if scalar else 11637,1000)
