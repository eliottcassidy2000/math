# The marked Witt carry loss remembers all three thicknesses

For the original two-digit carry ideals
```
(x^a,J), (y^b,K), ((x+y)^c,J+K−C_p),   1≤a,b,c≤p
```
in odd characteristic p, the [unequal-thickness rank theorem](https://github.com/eliottcassidy2000/math/blob/2b856e5ae384295e83a3492d656365d76772612e/research/witt-carry-loss-all-three-unequal-head-thicknesses.md) proves that the dimensions lost under the true carry depend only on t=a+b+c−2p. If the actions of the two named head variables x and y are retained, the picture changes: **for t≥4 the lost graded module determines the ordered triple (a,b,c)**. Already at t=3 it can distinguish triples with identical counts.

## A canonical module and its moments

Let R=K[x,y], u=x+y, f=x^a, g=y^b, H=R/(u^c,fg), and T=ann_H(f,g). Use the carry-loss module M=C_p T inside H, not a presumed inclusion between the true and linearized intersections. The [source reduction](https://github.com/eliottcassidy2000/math/blob/2b856e5ae384295e83a3492d656365d76772612e/research/witt-carry-loss-all-three-unequal-head-thicknesses.md#isolating-only-the-lost-block) identifies its homogeneous dimensions with the loss. Let E=R/(f,g,u^c). The perfect complete-intersection pairing on H identifies the graded dual of M, up to shift, with the quotient of E by the kernel of multiplication by C_p on E. In fact the dual of the map T→H given by multiplication by C_p identifies, by the H pairing and T^*≅E, with H→E given by the same multiplication. Its image is the principal ideal C_p E, which is that quotient up to a shift.

Write d=t−2, A=a−1, q=p−c. In the second complete-intersection pairing on K[x,y]/(x^p,y^p), take the top-degree functional
```
ell(F)=[x^(p−1)y^(p−1)] C_p x^(p−a)y^(p−b)(x+y)^(p−c) F,
    F homogeneous of degree d.
```
The dual pairing in the source shows precisely that the quotient above is the binary apolar algebra R/Ann(ell): a degree-i polynomial is in the annihilator iff ell vanishes on all its products with degree-(d−i) polynomials. The bounds t≤min(a,b,c) make this a pairing on ordinary homogeneous polynomials in the needed low degrees. The algebra has a perfect top pairing by construction, so its graded dual, shifted to start at zero, is the same R-module. In particular M is cyclic after shifting weight 2p to zero, and the action on its one-dimensional top weight determines ell up to scalar.

For m=0,...,d let h_m=ell(x^m y^(d−m)). The reciprocal-factorial identity in the rank theorem, retaining the alternating sign, gives a common nonzero scalar times
```
h_m ∝ (−1)^m / ((A−m)(A−m−1)...(A−m−q)).
```
None of these denominators, or the extra ones in the following adjacent ratios, vanishes in K: for m<d one has A−m−q−1≥1, and A≤p−1.

## Read the three thicknesses from three monomials

Let r_m=h_(m+1)/h_m. Then
```
r_m = −(A−m)/(A−m−q−1),     r_m/(1+r_m)=(A−m)/(q+1).
```
For t≥4 we can read m=0,1. Subtract the second registered value from the first to recover 1/(q+1), then use the first to recover A. Both have unique integer representatives in their indicated ranges, even if K is an extension of F_p. Thus we recover a=A+1, c=p−q, and b=2p+t−a−c. This is a statement for marked R-modules, not up to changes of x,y.

At p=7, the triples (6,6,6) and (7,6,5) have the same loss profile 1,2,1. Their marked functionals normalized by h_0 are (1,3,1) and (1,5,5), respectively. Therefore x²−y² annihilates the first loss module and does not annihilate the second. For t=2 the module is a single shifted copy of K. For t=3 its marked invariant is exactly the one ratio r_0 (its degree-one annihilator is x−r_0 y). At t≤1 there is no loss module. The moment ratios and readback were replayed directly from the integral carry coefficients on 664 ordered triples for p=3,5,7,11,13.

This is the [hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) with literal operators: equal graded dimensions forget the named x,y action. It complements the [rotated pair Witt chart](https://github.com/eliottcassidy2000/abstract-structures/blob/14b62756466c470b6d7d44060909baa64430bc4e/abstract-concepts/witt-rotated-pair-bases-versus-three-sector-obstruction.md), where original slot caps are also lost by changing charts. Neither calculation settles deeper-tail carry, the full source certificate, or a global shtuka comparison.
