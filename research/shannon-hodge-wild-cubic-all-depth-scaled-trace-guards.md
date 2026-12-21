# All-depth wild cubic trace-guard unit law

The [one-digit wild return calculation](./shannon-hodge-wild-ternary-unit-quotient-cyclic-cubic.md) and [Gauss's depth table](https://github.com/eliottcassidy2000/math/blob/9fc5ed3571b89d1904928a4752b758bcb218dd4f/research/gauss-hodge-wild-cubic-filtered-relative-units.md) extend to arbitrary compatible trace-guard thicknesses. This is an abstract family of local comparison orders; no assertion is made that every thickness comes from the geometric Mumford construction.

Let O be a totally ramified cubic integer ring over Z_3, pi a uniformizer, tau=Tr/3, K=ker tau, different exponent d in {3,4,5}, and a=1 for d=5, else 0. For e>=1, e<=s<=2e+a set
```
J(e,s)=3^e K+3^s Z_3
G_i=image(1+pi^i O) in G_1=(1+pi O)/(1+J(e,s)).
```
Then J is closed under multiplication, 1+J is a group, the conductor exponent of the J shore is max(3e,3(s+1)-d), and the following gives the *entire* filtration of abstract finite abelian groups. An entry [r,t,v] means C_(3^r) × C_(3^t) × C_(3^v) (zeros omitted).

```
i=1:
 d=4 cyclic              [e,e,s-1]
 all other cases         [e-1,e,s]

2<=i<3e, i=3k+j; put E=e-k, S=s-k:
 j=0                     [E,E,S]
 j=1, d=3 or 4           [E-1,E,S]
 j=1, d=5                [E,E,S-1]
 j=2, d=3                [E-1,E-1,S]
 j=2, d=4 or 5           [E-1,E,S-1]

i>=3e: G_i cyclic of order 3^max(0,s+1-floor((i+d)/3)).
```
For e=1,s=2+a this recovers the earlier depth table. The two exponent-four Galois types have the *same* subgroup profiles at every depth i>=2, at every admissible thickness, but differ in the full return group precisely when s>e. The index and conductor size alone still forget that type.

## Proof

J consists of x in 3^e O with tau(x) in 3^s Z_3. Products of two trace-zero elements have trace divisible by 3^a; thus closure follows from s<=2e+a. The ordinary logarithm and exponential identify 1+J with J. For x=3^e y in J, every nonlinear log/exp term has scalar valuation at least 2e before applying tau, since ek-v_3(k!)>=2e for k>=2. When s=2e+1, a=1 and tau mod3 is multiplicative (the trace-zero Gram matrix vanishes mod3). Therefore tau(y^k) is divisible by3 for every positive k, and even the nonlinear terms have trace in 3^s. The series converge and are inverse on 3^e O.

For depth i>=2, log is an isomorphism from 1+pi^iO to pi^iO: indeed i/3>1/(3-1). If i<3e, J is contained in pi^iO. Use O basis (1,pi,pi^2) and J basis (3^s,3^e(pi-tau(pi)),3^e(pi^2-tau(pi^2))). The ideal pi^(3k+j)O has bases with coordinate scales:
```
j=0: (3^k,3^k,3^k)
j=1: (3^(k+1),3^k,3^k)
j=2: (3^(k+1),3^(k+1),3^k).
```
These are bases since every listed vector is in the ideal and its determinant index is 3^(3k+j). Divide each row of the J matrix by the corresponding scale. At j=0 both off-diagonal entries in the scalar row are eliminated using their lower diagonal rows. At j=1 the off-diagonal row has coefficients 3^(E-1) times tau(pi),tau(pi^2). At least one tau coefficient is a unit for d=3,4, whereas both are divisible by3 for d=5. An invertible change among the two equally scaled lower columns reduces the first case to a two-by-two block with off-diagonal valuation E-1 and determinant valuation E+S-1. At j=2 the first off-diagonal entry can always be eliminated; the remaining one has valuation E-1+v3(tau(pi^2)), which equals E-1 at d=3 and is at least E otherwise. This gives exactly the displayed Smith exponents. The tau valuations follow from Newton sums of an Eisenstein polynomial X^3+uX^2+vX+w: tau(pi)=-u/3, tau(pi^2)=(u^2-2v)/3 and d=min(5,1+3v3(u),3v3(v)).

For i>=3e the ideal pi^iO sits inside 3^e O, where quotient by J is entirely the trace coordinate tau mod3^s. Trace duality gives Tr(pi^iO)=3^floor((i+d)/3) Z_3, proving the cyclic row. The same identity gives the largest ideal in J, pi^max(3e,3(s+1)-d) O.

Finally log on 1+pi O is injective since its kernel is killed by cubing (cubes lie in 1+3O) and the cubic field cannot contain a nontrivial cube root of unity. Its image M lies in O: each term pi^k/k has nonnegative valuation. It contains pi^2O and M/pi^2O has order3; hence M has index3 in O and contains 3O. Write M as the kernel modulo3 of a nonzero linear functional lambda on O/3O.

If lambda vanishes on K, then M is exactly tau^(-1)(3Z_3), and M/J has exponents [e,e,s-1]. Otherwise choose a basis k1,k2 of K with lambda(k1)=1 and lambda(k2)=0. A basis of M is (1-c k1,3 k1,k2), where c is an integral lift of lambda(1); the J generators are 3^e k1,3^e k2,3^s 1. Their off-diagonal coefficient c*3^(s-1) is divisible by 3^(e-1), giving [e-1,e,s]. It remains to identify the lambda|K=0 case. This is equivalent to tau(M) contained in 3Z_3. The depth-two ideal passes exactly when d>=4, and the shallow residue tau(log(1+pi)) mod3 equals - (u+2v+w)/3 mod3 by the earlier marked cube calculation. At d=5 the w term is a unit; at d=4 it vanishes precisely when u+w=0 mod9, equivalently discriminant square and cyclic cubic. This completes the proof.

## Structural connections

This turns the earlier fixed-depth conductor into a two-parameter budget. It is the same precise distinction between named transport and coarse Smith profile as in the observation/gluing atlas's residue-tree precision rule, the Toda companion/kernel filtration, and the paired golden-quintic phase cut. The e,s conditions are necessary for the displayed log proof rather than a claim of arbitrary independent spectral scaling. The unit group at depth one keeps a Galois bit absent in every depth-two-or-later abstract group, no matter how fine the trace guard is.
