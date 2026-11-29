#!/usr/bin/env python3
from collections import Counter
from math import comb

def T(n):
    return n*(n+1)*(n+2)//6

def jet(n, p):
    return (3*(n+1)**2 - 1)*pow(6,-1,p)%p

def hensel_T(target, n, p, known, wanted):
    assert T(n)%p**known == target%p**known and jet(n,p)
    for i in range(known,wanted):
        d=p**i
        n+=d*((target-T(n))//d * pow(jet(n,p),-1,p)%p)
    assert T(n)%p**wanted == target%p**wanted
    return n%p**wanted

def crt(a, m, b, n):
    return a+m*((b-a)*pow(m,-1,n)%n)

def marked_five(r, factors, broken):
    """Return exact CRT representatives; factors are (prime, exponent)."""
    gamma=dict(factors).get(5,0)
    if broken:
        pairs=[(a,b) for a in range(1,5) for b in range(5)
                if a!=b and (T(b)-T(a)-r)%5==0]
        a,b=pairs[0]
        v=[a+5*j for j in range(4)]+[b]
        v[4]=hensel_T(r-sum(map(T,v[:4])),b,5,1,max(2,gamma))
    else:
        a=next(a for a in range(1,5) if (5*T(a)-r)%5**min(gamma,2)==0)
        v=[a+5*j for j in range(5)]
        if gamma>2:
            v[4]=hensel_T(r-sum(map(T,v[:4])),v[4],5,2,gamma)
    m=5**max(2,gamma)
    for p,k in factors:
        if p==5:
            continue
        if p in (2,3):
            d=p**(k+1)
            if p==2:
                inv=lambda u:T(2*u+1)
            else:
                inv=lambda u:T(3*u)
            u=0
            for i in range(k):
                u=next(u+j*p**i for j in range(p) if (inv(u+j*p**i)-r)%p**(i+1)==0)
            w=[2*u+1 if p==2 else 3*u,0,0,0,0]
        else:
            d=p**k
            representatives={T(i)%p:i for i in range(p) if jet(i,p)}
            a,b=next((representatives[x],representatives[(r-x)%p])
                     for x in representatives if (r-x)%p in representatives)
            w=[hensel_T(r-T(b),a,p,1,k),b,0,0,0]
        v=[crt(a,m,b,d) for a,b in zip(v,w)]
        m*=d
    return [a if a else m for a in v]

def main():
    print('a, packet sum, mod 25, mod 125')
    for a in range(1,5):
        s=sum(T(a+5*j) for j in range(5))
        assert s==5*((a+11)**3+149*(a+11))//6
        print(a,s,s%25,s%125)
    for p in [5,11,17,257,65537]:
        b=Counter(T(i)%p for i in range(p))
        if p!=11:
            assert Counter(b.values())=={1:(p-1)//2,3:(p+1)//6}
        print('p, image size, fibre sizes',p,len(b),sorted(Counter(b.values()).items()))
    for broken in (False,True):
        fac=[(2,4),(3,3),(5,4),(11,2),(17,1)]
        M=1
        for p,k in fac:M*=p**k
        tried=0
        for r in range(100):
            if not broken and r%25 not in (0,5,20):continue
            V=marked_five(r,fac,broken)
            assert len(set(V))==5 and min(V)>0 and max(V)<=6*M
            a=V[0]%5
            assert a and all(V[j]%25==a+5*j for j in range(4))
            assert (V[4]%5!=a if broken else V[4]%25==a+20)
            assert (sum(map(T,V))-r)%M==0
            tried+=1
        print('mixed-modulus controls',broken,M,tried)
    D,c4,c6=-11,16,-152
    u=(D//11)*pow(c4**3,-1,11)%11
    assert u==8 and -c6%11==9 and (-u)%11==3 and pow(3,5,11)==1
    assert pow(11,5,25)==1 and pow(11,5,125)!=1 and pow(11,25,125)==1
    # Lambda = 2-zeta-zeta^-1 has minimal polynomial with value -11 at 0.
    # Relation gives lambda^5/11 = 1 modulo lambda.
    # coeffs of lambda^5-11lambda^4+44lambda^3-77lambda^2+55lambda-11
    real=[1,3,-3,-4,1,1]
    shifted=[-sum(real[i]*comb(i,j)*2**(i-j)*(-1)**j
                  for i in range(j,6)) for j in range(6)]
    assert shifted==[-11,55,-77,44,-11,1]
    for c in range(5):
        # Reduction of (q/11) times eta^(c-1) divided by eta^c.
        assert u*pow(3,c-1,11)*pow(3,-c,11)%11==10
        assert (pow(3,c-1,11)==1)==(c==1)
    print('ramified split index: 1; cyclic indices: 0, 2, 3, 4')
    print('Tate q/11 residue:',u,'; unramified orders:',5,25)

if __name__=='__main__':
    main()
