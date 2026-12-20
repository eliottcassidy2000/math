# One symmetric product suffices on the Paley tournament rail; the graph rail needs a scalar-depth mark

This extends [Euler's q≡3 mod 8 twist-product read](https://github.com/eliottcassidy2000/math/blob/fd177156039ba1d272c16bc2a20ae5a92bc9681a/research/euler-paley-root-triangle-extension-decision.md) and [Hadamard's extension law](https://github.com/eliottcassidy2000/math/blob/1db907be3c58617dcd02eba9fe69ae0091f47f08/research/hadamard-paley-root-triangle-even-extension-two-primary-law.md) to every odd field for a split elliptic cubic. This is finite-field torsion information, not rational rank.

Let q be odd, E/F_q have full rational 2-torsion, E' be its quadratic twist. Put
```
N=#E(F_q), N'=#E'(F_q), P=NN'=#E(F_(q²)),
H=v₂(P), h=v₂(2(q+1)), e=v₂(n).
```
Here n is the extension degree. Write C(j) for a cyclic group of order 2^j.

## Tournament rail q≡3 mod 4: all even extensions from one symmetric product

The two count valuations k=v₂(N), l=v₂(N') are exactly the unordered pair
```
{k,l} = {H/2,H/2}            if H<2h,
{k,l} = {h,H−h}              if H>2h.
```
Equality H=2h is impossible. This is elementary: unequal valuations have minimum h because N+N'=2(q+1); equal valuations have common value strictly below h since their odd parts sum to an even number. The product gives their sum.

In this rail Hadamard's cyclic and transitive cases can now be written together. The odd-extension pair of 2-primary groups is C(1)×C(k−1), C(1)×C(l−1) in some order. Every even extension of either base side has
```
C(k−1+e) × C(l−1+e).
```
The symmetric product valuation and q alone recover both unordered exponents, regardless of whether q≡3 or 7 mod 8. The original root tournament is cyclic exactly when H=4; otherwise it is transitive. Naming which base curve has which valuation still needs a base-side mark. No triangle mark is needed to recover the unordered extension groups.

## Graph rail q≡1 mod 4: the exact missing datum is scalar depth

Let M be Frobenius on the 2-adic Tate module. Rational 2-torsion means M=I+2B. Since det M=q≡1 mod4, trace B is even. Its reduction mod2 therefore has characteristic polynomial X² or (X+1)². Exactly one of B,I+B is invertible. Equivalently one of the base twist matrices M−I,M+I has elementary-divisor valuations (1,1), and the other has valuations (a,b), 1≤a≤b, a+b=H−2.

Thus the two odd-extension 2-primary groups are C(1)^2 and C(a)×C(b), with the latter on the base side whose count is more highly divisible by two. For even n the group on either side is
```
C(a+e) × C(H−2−a+e).
```
For e=1 this follows from the product (M−I)(M+I), one factor being precisely twice an integral unit. Further doubling adds one to each elementary-divisor valuation: M²≡I mod4, so (M^(2^j)+I)/2 is an integral unit for j≥1. Odd powers have a unit quotient by M−I (and analogously on the twist). Here a is the greatest k for which the larger base side has all of E[2^k] rational: equivalently M≡±I mod 2^k, with the correct sign. The determinant gives a≤v₂(q−1); also a≤floor((H−2)/2).

In particular if q≡5 mod8, this scalar depth can only be one or two. By the [square criterion of Bekker–Zarhin](https://arxiv.org/abs/1702.02255), E has full rational 4-torsion iff all the three pairwise root differences are squares (χ(−1)=+1); the twist has full 4-torsion iff all three are nonsquares. So exactly one further graph bit (all-three-same color versus mixed) suffices alongside P for every even-extension group in this residue class. This is an undirected Paley square graph, not a tournament.

For q≡1 mod8 one more bit need not be enough. The scalar-depth mark can be read by testing halves successively: when full E[2^k] is already rational, two basis points have rational halves iff full E[2^(k+1)] is rational. No unbounded orbit search is required for a given finite group; the determinant and point-count valuations bound the number of tests.

## Explicit same-count witnesses and the first missing marks

For Legendre E_λ:y²=x(x−1)(x−λ), direct character sums give:
```
q   λ    N   N'  a  b   quadratic-extension 2-primary factors
13  3    16  12  1  3   C(2)×C(4)
13  4    16  12  2  2   C(3)×C(3)
73  4    64  84  2  4   C(3)×C(5)
73  9    64  84  3  3   C(4)×C(4)
```
The q=13 examples have identical exact counts, hence identical Euler factors over all extensions, but mixed versus monochromatic base root graphs and different torsion groups. At q=73 both base root graphs are entirely square. They also have identical counts over all extensions and agree on full rational 4-torsion. At λ=4 the three order-two roots have chosen halves with respective square-halving marks (true,false,false); λ=9 gives (true,true,true). For each root r, a rational half has x=r+sqrt((r−s)(r−t)); testing its three differences by the square criterion determines whether it is a double. Because full 4-torsion is already rational, all half choices differ by rational doubles, so their divisibility is independent of the choice. The marks imply full 8-torsion only in the second case and the displayed exponents follow from N=64.

The finite checks use only exact square tables and cubic character sums. This is a same-field distinction between point-count or spectral information and integral torsion depth. It provides a precise local analogue of retaining a comparison lattice rather than the separated spectral factors, not an inference about an elliptic curve's rational rank or absolute-shtuka existence.
