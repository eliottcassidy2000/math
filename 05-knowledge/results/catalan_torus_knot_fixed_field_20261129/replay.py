#!/usr/bin/env python3
from collections import Counter
from itertools import combinations

P=(1<<11)-1  # Phi_11 over F_2, irreducible because ord_11(2)=10.

def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1
        if a>>10:a^=P
        b>>=1
    return r

def power(a,n):
    y=1
    while n:
        if n&1:y=mul(y,a)
        a=mul(a,a)
        n>>=1
    return y

def main():
    assert [j for j in range(1,11) if pow(2,j,11)==1]==[10]
    assert pow(2,5,11)==10
    z=2
    assert power(z,11)==1 and z!=1
    v=z^power(z,10)
    basis=[power(v,2**i) for i in range(5)]
    field32={a for a in range(1024) if power(a,32)==a}
    sums={0}
    for b in basis:sums|={a^b for a in sums}
    assert sums==field32 and 1 not in basis and len(sums)==32
    total=0
    for b in basis:total^=b
    assert total==1
    # Multiply the five linear factors for the trace polynomial.
    c=[1]
    for a in basis:
        d=[0]*(len(c)+1)
        for j,b in enumerate(c):
            d[j]^=mul(a,b)
            d[j+1]^=b
        c=d
    assert c==[1,1,1,0,1,1]
    print('inverse-pair normal basis:',basis,'; polynomial:',c)
    for m in (1,2,5,10):
        q=2**m
        V={a for a in range(1024) if power(a,q)==a}
        assert len(V)==q
        r=Counter(power(a,11) for a in V)
        for k in (1,2):
            N=1+sum(r[mul(power(x,k),1^x)] for x in V)
            assert N==(1345 if m==10 else q+1)
            print('branch exponent:',k,'field size:',q,'points:',N)
    h=Counter(power(a,33) for a in range(1024))
    assert set(h)==field32 and h[0]==1
    H=sum(h[a]*h[a^1] for a in field32)+33
    assert H==32769
    print('Hermitian curve over 1024:',H)
    sums=[abs(sum(c)-sum(set((2,3,5,7))-set(c))) for c in combinations((2,3,5,7),2)]
    assert sorted(sums)==[1,1,3,3,7,7]
    assert (3**2-2**3,5**2-3**3)==(1,-2)
    assert 108%25!=0

if __name__=='__main__':
    main()
