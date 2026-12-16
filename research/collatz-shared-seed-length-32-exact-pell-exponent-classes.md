# Four exact exponent classes for the length-32 shared-seed witness

For the [explicit square pair](https://github.com/eliottcassidy2000/math/blob/82205518aa69a424ec2bd4e549a6bce330ba697d/research/collatz-shared-seed-exact-length-32-two-raw-square-fresh-joins.md) and the same initial Pell point (2,1), fix the rung k=7. Among all nonnegative exponents the positive shared seeds occur in exactly these four classes modulo **3868018736627712**:
```
1396758314638357
1421931636481045
2201771712707992
2226945034550680
```
In particular the stated witness exponent is the smallest in this orbit on this rung. This is not a minimum across other Pell orbits, tape pairs, or rungs.

Write A=14755320499, C=−92064214136, D=6973568802, and B=(D x²−C)/A. The ternary condition is automatic as soon as B is integral because D is divisible by 3^20 and A is a unit there. The two remaining congruences are (D x^2 ≡ C pmod A) and (D x^2 ≡ C+A 2^{21} pmod {2^{24}}). The first uses the actual named square, not the whole Pell point.

- Modulo A, take sqrt(6)=3423591948. The coordinate 3x+sqrt(6)y is nonzero with conjugate 30 divided by it, so it determines the pair. The matrix acts by multiplication by 6847183901, of order A−1. The x² congruence leaves ±1860737602 as x and ±31641603 as y. Their four exponents collapse to two classes (4920977179,5666050279) modulo (A−1)/2, since multiplication by −1 preserves x².
- Modulo 2^23, divide D and the right-hand side of the dyadic congruence by 2. Replay the Pell point over its full 2^21 step period. The x² condition holds at exactly two exponents modulo 2^19: 416789 and 523672.
- These odd and dyadic periods are coprime, giving the four displayed CRT classes. Every nonnegative exponent in the classes is large enough for the affine height and first-meeting checks in the witness note. This is the least period: modulo the odd part no nonzero translation can preserve a two-element subset, while the two dyadic residues are not antipodal. The product CRT set has exactly the product of these stabilizers.

## Replay

```python
from math import isqrt, prod
A=14755320499; C=-92064214136; D=6973568802
def prime(p):return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
assert prime(A)
fs=[2,3,1523,1614721]; assert prod(fs)==A-1 and all(map(prime,fs))
r=3423591948; g=6847183901
assert r*r%A==6 and g==(5+2*r)%A
assert pow(g,A-1,A)==1 and all(pow(g,(A-1)//p,A)!=1 for p in fs)
Z=[(5666050279,1860737602,31641603),(4920977179,1860737602,14723678896),
   (12298637428,12894582897,31641603),(13043710528,12894582897,14723678896)]
for e,x,y in Z:
 assert (3*x+r*y-(6+r)*pow(g,e,A))%A==0
 assert (3*x*x-2*y*y-10)%A==0 and (D*x*x-C)%A==0
assert len({(x,y) for _,x,y in Z})==4
odd=(A-1)//2; low=2**19
assert {e%odd for e,_,_ in Z}=={4920977179,5666050279}
m=2**23; x,y=2,1; ns=[]
for e in range(2**21):
 if ((D//2)*x*x-(C+A*2**21)//2)%m==0:ns.append(e)
 x,y=(5*x+4*y)%m,(6*x+5*y)%m
assert (x,y)==(2,1)
assert ns==sorted(a+j*low for a in [416789,523672] for j in range(4))
es=sorted(a+odd*((b-a)*pow(odd,-1,low)%low) for a in {4920977179,5666050279} for b in {416789,523672})
assert odd*low==3868018736627712
assert es==[1396758314638357,1421931636481045,2201771712707992,2226945034550680]
```
