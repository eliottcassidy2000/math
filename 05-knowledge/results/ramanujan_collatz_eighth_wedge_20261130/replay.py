from itertools import product
from fractions import Fraction
from math import gcd

def ck(v):
    if not v:raise AssertionError("exact replay failed")

def table(q):
    m=q//2;n=m+2;alpha=m+1
    cells={(a,b) for a in range(1,m+1) for b in range(a,m+1)}
    ck({(a-1,b+1) for a,b in cells}=={(i,j) for i in range(n) for j in range(i+2,n)})
    for a,b in cells:
        A,B=alpha-b,alpha-a
        i,j=a-1,b+1
        ck((A-1,B+1)==(n-1-j,n-1-i))
        ck(((a*b-A*B)%q==0)==(a==A and b==B))
    for x,y in product(range(q),repeat=2):
        X,Y=min(x,q-x),min(y,q-y)
        sx,sy=(1 if X==x else -1),(1 if Y==y else -1)
        ck((x*y-sx*sy*X*Y)%q==0)
    for eps in (-1,1):
        for x in range(1,101,2):
            r=3*x+eps;k=(r&-r).bit_length()-1
            a=(3*pow(2,-k,q))%q;b=(eps*pow(2,-k,q))%q
            u=x%q; ar,ur=min(a,q-a),min(u,q-u)
            sg=(1 if ar==a else -1)*(1 if ur==u else -1)
            ck((sg*ar*ur+b)%q==(r>>k)%q)
    return len(cells)

def incidence(p):
    pts=list(product(range(p),repeat=2))
    lines=[{(a,(y-a*x)%p) for a in range(p)} for x,y in pts]
    for i,(x,y) in enumerate(pts):
        for j,(u,v) in enumerate(pts):
            g=gcd(x-u,p)
            ck(len(lines[i]&lines[j])==(g if (y-v)%g==0 else 0))
    sq=max(p*gcd(k,p) for k in range(1,p))
    multiplicities={}
    for k in range(p):
        g=gcd(k,p); v=p*g
        multiplicities[v]=multiplicities.get(v,0)+p//g
    multiplicities[0]=p*p-sum(multiplicities.values())
    return sq,sq<=4*(p-1),sorted(multiplicities.items())

def four_walk(q):
    b=pow(2,-1,q);a=(3*b)%q; inv=pow(a,-1,q)
    for x in range(q):
        ck((a*((inv*(x+b))%q)+b)%q==(x+1)%q)
    if q>=6000:
        L=5
        freq=[(2**(L+1-j)*3**j) for j in range(L+1)]
        ck(max(freq)<q and 3**(L+1)<q)
        ck(all(a*u%q==v and (b*u)%q==u//2 for u,v in zip(freq,freq[1:])))
        lower=4*(1-Fraction(5*freq[-1]**2,q*q))*(1-Fraction(5,(L+2)**2))
        ck(lower>0 and lower**2>12)
        return lower

def main():
    print('table wedges',[(q,table(q)) for q in (3,5,7,9,11,15,21,57)])
    for q in (3,5,7,9,11,15,21,25):print('incidence Gram',q,incidence(q))
    for q in range(3,202,2):
        r=min(d for d in range(2,q+1) if q%d==0)
        ck((q*q<=4*(q-1)*r)==(r==q or q==9))
    for q in (5,7,11,35,6001,8191,65537):
        b=four_walk(q)
        if b:print('exact rayleigh lower bound at',q,b,'above Ramanujan bound')
if __name__=='__main__':
    main()
