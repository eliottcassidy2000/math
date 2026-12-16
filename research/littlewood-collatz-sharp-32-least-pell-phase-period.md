# The k=7 sharp-32 witness has four phases in its least period

For the [exact common-seed 32+32 pair](https://github.com/eliottcassidy2000/math/blob/65b1be55cefb0930b29d98efea07d1b28548c7ca/research/littlewood-collatz-first-common-seed-square-pair-sharp-32.md), fix the Pell orbit `(6+√6)(5+2√6)^e` and k=7. Keeping the entire modular point gives an exponent period of 15,472,074,946,510,848. Keeping only whether the **same two raw sums are squares on the marked common seed** gives the strictly smaller least period **3,868,018,736,627,712**, with four accepted residues:
```
1396758314638357
1421931636481045
2201771712707992
2226945034550680
```
Thus the first exponent in this particular orbit is 1,396,758,314,638,357. This is not a global minimum seed over all Pell orbits, all k, or all tape pairs.

The guard is X²≡9C mod 9A, with 9A=2²³·3²·14755320499. The norm is 30. At the large prime, the norm plus this squared-coordinate guard allows at most four ordered pairs, and direct modular powering supplies all four at distinct exponents in the full order p−1. At 2²³, lift the exponents one bit at a time; each orbit period either stays constant or doubles, since multiplication by a fixed integral norm-one unit maps the fiber over the previous residue point by a translation on the kernel when returning. The replay can discover the same periods by explicit doubling. Modulo 9 the guard is automatic along this orbit. Combine the finite exponent sets with generalized CRT, then check the stabilizer of the resulting 16 phases. Any symmetry must move the smallest phase to another displayed phase, so the least-period test only uses fifteen candidate translations. The square guard forgets more than the full local point, even after both roots are tied to one seed.

```python
from fractions import Fraction as Q

B0=28633905319903232
S=58498535041007616
A,C=123776599580475392,60586259651158916
B,D=185664899370713088,90879389476738369
E=1396758314638357
PERIOD=15472074946510848
W=["00100011011011011111111111001011","00001011111111101111111100001011"]

def mul(p,q,m):
    a,b=p;c,d=q
    return ((a*c+6*b*d)%m,(a*d+b*c)%m)

def power(e,m):
    p=(5,2);q=(1,0)
    while e:
        if e&1:q=mul(q,p,m)
        p=mul(p,p,m);e//=2
    return q
p=14755320499
assert all(p%d for d in range(2,int(p**.5)+1))
O=p-1
assert O==2*3*1523*1614721
for d in [2,3,1523,1614721]:
    assert all(d%q for q in range(2,int(d**.5)+1))
    assert power(O//d,p)!=(1,0)
assert power(O,p)==(1,0)
ODD=[4920977179,5666050279,12298637428,13043710528]
for e0 in ODD:
    x0,y0=mul((6,1),power(e0,p),p)
    assert x0*x0%p==9*C%p and (x0*x0-6*y0*y0)%p==30
# An order-O orbit is injective since the starting pair has invertible norm 30.
# At most four pairs can satisfy x^2=9C and the norm equation mod p.
H=1; U=[0]
for j in range(1,24):
    q=2**j
    h=H
    while mul((6,1),power(h,q),q)!=(6%q,1):
        h*=2
    U=[a for u in U for a in range(u,h,H) if (mul((6,1),power(a,q),q)[0]**2-9*C)%q==0]
    H=h
from math import gcd, lcm
N=lcm(H,O)
Z=sorted({(a+H*((b-a)//2*pow(H//2,-1,O//2)%(O//2)))%N for a in U for b in ODD if (a-b)%2==0})
assert H==2097152 and N==15472074946510848 and len(Z)==16
assert all(mul((6,1),power(a,9),9)[0]%3==0 for a in range(6))
assert mul((6,1),power(6,9),9)==(6,1)
P=min(a-Z[0] for a in Z[1:] if {(w+a-Z[0])%N for w in Z}==set(Z))
assert P==3868018736627712
assert [a for a in Z if a<P]==[1396758314638357,1421931636481045,2201771712707992,2226945034550680]
print("four phases in exact least period", P)
```
