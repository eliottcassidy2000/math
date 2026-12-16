# Sharp ramification at every exponent in the explicit sqrt(2) octavic chart

Let W=√2 and X=Y with X+X⁻¹=W−2, and keep the marked chart field K=Q₂(W,X). For positive integer N, write s=v₂(N). Among finite dyadic extensions containing K, the smallest ramification index over Q₂ permitting the full four-coordinate projective representation with rational unit coefficients is
```
e_min = max(4, 2^s).
```
This extends the preceding [eighth-power veto over every unramified extension](https://github.com/eliottcassidy2000/math/blob/04d5528108ffe740bb2a68d5053491a0048cf398/research/octavic-sqrt-two-eighth-power-obstruction-all-residue-degrees.md). Here “rational unit coefficients” may even mean units in Q₂; the construction uses ±1. The lower bound is about this W, not an assertion for arbitrary β or a global coefficient lift.

## The quartic field supplies all eighth roots of unity after an unramified extension

Set a=(X−X⁻¹)/W; then a²=1−2W, and K=Q₂(W,a). Choose c∈Q₂ with c²=−7 and c≡11 mod 32; Hensel's lemma at 11 applies since 11²+7=128 and v₂(22)=1. Put a'=c/a. Then (a')²=1+2W, and
```
(a+a')²=2(1+c)=8[(1+c)/4].
```
The bracket has residue 3 modulo 8. Its quotient by 3 is a square in Q₂. Thus K contains √6, hence √3, and K=Q₂(√2,√3) since the marked Eisenstein quartic already gives degree four. Adjoining √5 is unramified: (1+√5)/2 satisfies T²−T−1, whose reduction is irreducible and separable. Since −15 is a square in Q₂, K(√5) contains i=√3√5/√(−15), and also (1+i)/W, a primitive eighth root of unity.

## The eighth-power veto controls every higher root

Any proposed four-coordinate representation makes X⁴/r a 2^s-th power for its first rational unit ratio r. Let L/K be a finite extension on which this happens, and enlarge K unramified to K₀ containing both its unramified quadratic extension above and the maximal unramified subextension inside L. Then
```
[LK₀:K₀] ≤ e(L/K).
```
Indeed, base change from the maximal unramified subextension of L/K cannot increase the remaining extension degree, which is e(L/K).

Put a₀=X⁴/r. Over K₀, a₀ is not an eighth power by the preceding all-residue-degree calculation. Choose the largest m≤2 such that a₀=b^(2^m) in K₀. Then b is nonsquare. Since K₀ contains the eighth roots of unity, all the 2^m-th roots of unity are themselves squares in K₀. For s≥m, every factor
```
T^(2^(s−m)) − ζ b,     ζ^(2^m)=1,
```
is irreducible. Here is a direct argument: over a field containing i, T^(2^j)−c is irreducible for every j≥1 if c is nonsquare. Start with j=1. A root of the irreducible polynomial at step j has norm −c, hence cannot be a square in its field; otherwise its norm would be a square. Thus adjoining a square root doubles the degree at step j+1. Apply this with c=ζb, which is nonsquare.

It follows that if s≥2, any root of T^(2^s)−a₀ generates over K₀ an extension of degree 2^(s−m)≥2^(s−2). Hence e(L/Q₂)=4e(L/K)≥2^s. The inherent chart ramification four handles s=0,1.

## Attainment

For s≥2 adjoin v with v^(2^(s−2))=X. The degree is at most 2^(s−2), so the lower bound just proved forces equality of ramification and total degree. The residue field is still F₂. Write N=2^s M with M odd. An odd root of v exists in the same field by Hensel at residue one; for such a root u, we have u^N=X⁴. At s=0 or 1 use instead an M-th root of X^(2^(2−s)) in K. In each case, the projective tuple is
```
[X² : X⁻² : −X² : −X⁻²] = [u^N : 1 : −u^N : −1].
```
Thus no residue-field enlargement reduces the ramification needed, and a single explicitly tracked radical tower attains it. This differs from enlarging a comparison field without retaining the coefficient-ratio mark.
