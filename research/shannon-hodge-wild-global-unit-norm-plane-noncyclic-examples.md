# Global units fill the local norm-one plane in three noncyclic wild cubic examples

[Nemenyi's conductor-nine scaled Picard calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/4f3c21f139710b990320406ab94999a71d010680/abstract-concepts/mumford-conductor-nine-scaled-guard-picard-norm.md) has a counterpart in noncyclic fields. The following is an exact statement about the *wild local factor modulo global units*, not a claim that the full global Picard group has no other factors.

Let O be the completion of a totally real cubic integer ring at a totally ramified prime over 3, K=ker tau for tau=Tr/3, M=log(1+pi O), and J(e,s)=3^e K+3^s Z3 as in the [all-depth guard family](./shannon-hodge-wild-cubic-all-depth-scaled-trace-guards.md). Let Lambda be the Z3-span of the logs of global norm-one units. At every compatible (e,s),
```
M/(J+Lambda) = C_(3^(s-delta)) direct sum
                 (K intersect M)/(3^e K+Lambda),
delta=1 when the local cubic is cyclic, else 0.
```
Thus the norm factor survives automatically; in the cyclic field it has one fewer digit than in the other wild fields. The trace-zero summand records precisely the missing local regulator lattice; no Leopoldt assertion is needed for this finite formula.

In each of these three noncyclic examples the global unit logs already span K intersect M:
```
Eisenstein polynomial       d    two global norm-one units
X^3-6X+3                   3    pi-2,       1-2pi
X^3+3X^2-9X+3              4    1-3pi+pi², -2+6pi-3pi²
X^3-9X-3                   5    1+3pi,      1+3pi-pi²
```
Their discriminants are 621,1620,2673 respectively, all positive. Consequently the wild principal gluing quotient is exactly C_(3^s) in each, independently of e. Contrast conductor nine's C_(3^(s-1)). Other primes and class group contributions are not computed here.

## Proof of the formula

The preceding local log computation proves M has index3 in O and contains 3O, with tau(M)=3^delta Z3. Write K_M=K intersect M. Choose m in M with tau(m)=3^delta. Then M=Z3 m direct sum K_M. A scalar 3^s differs from 3^(s-delta)m by 3^(s-delta)(3^delta-m) in K_M. In the noncyclic case delta=0, this difference belongs to 3^e K because s>=e. In the cyclic case M=3Z3 direct sum K, simply take m=3. Thus the generators of J split in this coordinate system, with scalar factor 3^(s-delta)m and trace-zero sublattice 3^e K. Global norm-one unit logarithms have trace zero, so quotienting by them gives the stated direct product. Global units with norm -1 can be multiplied by -1 to obtain norm-one principal local units: the residue sign equals the norm modulo3. The resulting wild local quotient maps naturally onto a norm quotient, with no assumed surjectivity of the full global Picard comparison.

## Exact finite unit certificate

Because the polynomial is Eisenstein, the uniformizer power basis is a local integral basis. Trace-zero coordinates are simply the pi and pi² coefficients in basis pi-tau(pi), pi²-tau(pi²). In the noncyclic cases K_M has index3 in K by the index of M and surjectivity of tau(M). Hence two log vectors whose coordinate determinant has valuation exactly one already span K_M over Z3.

The following uses integer polynomial reduction and logs mod9. For t in pi O, every term t^k/k for k>=10 has valuation >=2 in units of 3. Terms k<=9 retain exact division by the 3-part of k (all coefficients divisible by it); the prime-to-3 part is inverted modulo9. This is a finite exact check, no real approximations.
```python
cases=[
 ((0,-6,3),(-2,1,0),(1,-2,0),3),
 ((3,-9,3),(1,-3,1),(-2,6,-3),4),
 ((0,-9,-3),(1,3,0),(1,3,-1),5)]
def val3(n):
    a=0
    while n and n%3==0: a+=1;n//=3
    return a
for (u,v,w),A,B,d in cases:
    def mul(a,b):
        c=[0]*5
        for i in range(3):
            for j in range(3): c[i+j]+=a[i]*b[j]
        for k in (4,3):
            c[k-1]-=u*c[k];c[k-2]-=v*c[k];c[k-3]-=w*c[k]
        return tuple(c[:3])
    def norm(a):
        a,b,c=a,mul(a,(0,1,0)),mul(a,(0,0,1))
        return a[0]*(b[1]*c[2]-b[2]*c[1])-b[0]*(a[1]*c[2]-a[2]*c[1])+c[0]*(a[1]*b[2]-a[2]*b[1])
    def logmod9(a):
        t=(a[0]-1,a[1],a[2]);p=(1,0,0);r=[0,0,0]
        for k in range(1,10):
            p=mul(p,t);g=3**val3(k);assert all(x%g==0 for x in p)
            for j in range(3): r[j]=(r[j]+(-1)**(k+1)*(p[j]//g)*pow(k//g,-1,9))%9
        return r
    assert A[0]%3==B[0]%3==1 and norm(A)==norm(B)==1
    D=u*u*v*v-4*v**3-4*u**3*w-27*w*w+18*u*v*w
    assert D>0 and val3(D)==d
    l,m=logmod9(A),logmod9(B)
    det=l[1]*m[2]-l[2]*m[1]
    assert val3(det)==1
    print(D,l,m,det)
```
The determinants modulo9 are 6,3,6 respectively. The exact representatives from the calculation are 42,-24,24. Since the global units are integral algebraic integers of norm1, their inverses are integral. Their two independent log coordinates provide the necessary global norm-one lattice at all depths at once.

## Structural dictionary

The local-to-global loss is a genuine regulator quotient, rather than a norm guess. This is the same marked-index pattern as the golden-quintic integral comparison, the cyclotomic Galois displacement register, and the absolute gluing atlas's distinction between local Smith data and the named global denominator. Here two concrete global sections meet the entire local trace-zero budget; the norm height still survives as a separate digit axis. No geometric line bundle construction follows from this coefficient-order computation.
