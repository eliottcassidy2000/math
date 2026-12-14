# The Hall cubic splitting fibers are fibers of a 3-isogeny

[Ramanujan's trace calculation](https://github.com/eliottcassidy2000/math/blob/dd968d76e744e829a6891c12aac32c01315aeb27/research/ramanujan_hall_cubic_splitting_elliptic_frobenius_trace_20261214.md) counts splitting types in the parameter family. Here is a pointwise refinement: the curve used to count them also decides the type of **each** separable member, by membership in an index-three subgroup. In the inert prime lane one scalar multiplication suffices after the discriminant sign.

## Pointwise test

Work over F_p for p>3. Let k≠0 and d=−27k⁴+9k²−1≠0. If d is a nonsquare, f_k(X)=X³−X²+3k²X−k² has type (1,2). Otherwise choose either s with s²=d and put
```
P = (3−27k², −27ks) on E1: Y²=Z³−27.
E0: y²=z³+1
Phi(z,y) = ((z³+4)/z², y(z³−8)/z³).
```
Then f_k splits if and only if P belongs to Phi(E0(F_p)); otherwise f_k is irreducible. The subgroup has index three; the choice of s negates P and cannot change membership. The two nonzero cosets exchange when the orientation (choice of s) reverses. For p≡2 mod 3 the image test is simply [(p+1)/3]P=O.

## Why the test holds

Put r=k/X to exchange f_k for the monic cubic g_k(r)=r³−3kr²+r−k. Then k=r(1+r²)/(1+3r²). Given one root r, the possible second root t satisfies
```
(1+3r²)t²−2rt+1+r²=0.
```
Thus the smooth ordered-root curve C is modeled by w²=−3r⁴−3r²−1, with w=(1+3r²)t−r. The oriented discriminant cover D is s²=−27k⁴+9k²−1. In fact
```
s = (r−t)(r−u)(t−u)/2
  = w(1+3r⁴)/(1+3r²)²,
```
where u is the third root. The factor (r−t)(r−u) is g'_k(r), and t−u=2w/(1+3r²). Each D-point above a nonzero separable parameter therefore has three geometric C-points, permuted by cyclically rotating the ordered roots; rational lifts exist exactly when all roots are rational.

Consider the two vertical double covers:
```
C -> E0 : (r,w) -> (−1−3r², −3rw)
D -> E1 : (k,s) -> ( 3−27k², −27ks).
```
Substitution of the formulas for k and s gives Phi after the first map, or the second map after C->D. For example 3−27k²=z+4/z², and the y-coordinate ratio is (z³−8)/z³. The vertical involutions are (r,w)->(−r,−w) and (k,s)->(−k,−s) and they commute with the top map. The bottom map takes O to O, has degree three (inspect the rational function of z), and has kernel O,(0,±1), as seen from its poles. It is therefore a separable 3-isogeny; see [Sutherland's isogeny notes](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec05.pdf). There are no exceptions on the stipulated k,s lane: a root of g has 1+3r²≠0, and the two vertical sheets above P are distinct because k≠0. Each geometric point Q in Phi^{-1}(P) has a unique preimage on C mapping to the chosen D sheet. Indeed the two geometric vertical preimages are exchanged by the involution and therefore map to the two distinct D sheets. Uniqueness makes that preimage rational whenever Q and the chosen D sheet are rational. Conversely a rational ordered lift maps to rational Q. This proves the pointwise claim without having to select origins on the quartics.

Since isogenous elliptic curves over a finite field have equal point counts, the rational kernel of size three gives index three. For p≡2 mod 3, cubing is bijective, so #E1=p+1. Its 3-primary part is cyclic: the 3-division polynomial is 3Z(Z³−108); Z=0 gives no rational points because −27 is a nonsquare, and the unique root of Z³=108 has Y=±9. Thus E1(F_p) has exactly three elements killed by 3 and the unique subgroup of index three is the kernel of multiplication by (p+1)/3. For other primes use the isogeny image, without assuming the inert shortcut. The quartics have no real points; the commuting maps do not assert rational origins or turn a real optimization problem into a real elliptic group law.

## Replay and scope

The attached Node.js replay checks 4,346 nonzero separable k for primes 5 through 211 (4,324 oriented square-discriminant points and 2,172 inert scalar checks). At p=23 the split parameters are exactly 1, 11, 12, 22. The irreducible parameters are 3, 4, 5, 7, 16, 18, 19, 20. Counts agree with Ramanujan; this identifies which parameters contributed.

The [ternary full-degree atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/3922669af688df82ee8e49ac1bde8bf4e67abd67/abstract-concepts/hall-ternary-full-degree-small-integer-coefficients.md) separates real median feasibility from finite arithmetic certificates. This keeps the same boundary: the isogeny classifies the finite reductions of one gauge family, not all ternary gauges, real optimum values by reduction, or Erdős #600.
