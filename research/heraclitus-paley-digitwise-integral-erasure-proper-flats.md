# The missing Paley trace direction disappears on every proper affine flat

[Kaczynski's digitwise integral and line theorem](https://github.com/eliottcassidy2000/math/blob/d5c6ae882c8389547f6e40471c247971d6c0a869/research/paley-trace-exception-formal-integral-and-line-rank.md) identified the missing row-space direction in the completed fixed-edge Paley elliptic trace table. This extends the local statement beyond lines. Normalize the fixed edge to 0,1. Write q=p^r≡3 mod 4, h=(p−1)/2, and let V be the polynomial box spanned by x^e whose base-p digits are all at most h. In exceptional characteristic the surviving polynomial space is ker Λ, where Λ(x^e)=∏(e_i+1)^−1. In other cases it is V. All comparisons below are over F_q in characteristic p.

**Flat theorem.** For p≥7 and every proper affine F_p-flat L⊊F_q,
```
restrictions to L of ker Λ = restrictions to L of V
```
in the exceptional case, with the same equality on any subset of L. Thus the one missing direction costs **no** local rank on any proper affine flat, not just on lines. This equality does not say V interpolates every function on an arbitrary flat.

**Subfield-line theorem.** For any proper subfield F_{p^k}⊊F_q, the full box does interpolate every function on an affine F_{p^k}-line. Hence the completed trace rows allowed on such a line are independent for p≥7. In characteristic 3 the same is true after dropping the midpoint zero row if present; no other ranks are lost there. The result concerns the completed local trace table, not rational rank or BSD.

## Kill the integral on the flat without changing any value on it

Write L=a+U, with U a k-dimensional F_p-subspace, k<r. Its monic subspace polynomial g_U(x)=∏_{u∈U}(x−u) is linearized, with leading term x^(p^k). To see this inductively, extend U by a new direction v: the polynomial for U+F_p v is ∏_{λ∈F_p}(g_U(x)−λ g_U(v))=g_U(x)^p−g_U(v)^(p−1)g_U(x). The affine version g(x)=g_U(x−a) still has the form x^(p^k)+Σ_{i<k} a_i x^(p^i)+a_* and vanishes everywhere on L. It lies in the box.

Put μ=1/2. On constants and linear digit monomials the functional is simply evaluation at μ, so Λ(g)=g(μ). If μ∉L this is nonzero: subtract Λ(f)/Λ(g) times g from any interpolant f and every local value is unchanged. If μ∈L, write y_i=x^(p^i)−μ; then g=y_k+Σ_{i<k} a_i y_i. The product y_k g is still in the box because p≥7 and k<r. Distinct centered digits integrate to zero, while Λ(y_k²)=1/12. Thus y_k g is a nonzero-integral vanishing polynomial and gives the same correction, proving the flat theorem.

## Why the full box interpolates on a subfield line

Write x=a+bz for z∈F_{p^k} and b≠0. For each j<k the digit variables x^(p^j) and x^(p^(j+k)) are both affine linear in z^(p^j) and have nonzero linear coefficients, since z^(p^k)=z. The two sets of digit slots are disjoint and exist since k is a proper divisor of r. For an exponent e<p^k, split each base-p digit e_j into i_j+i'_j with both terms between zero and h. Take the product of those paired digit powers: as a polynomial in z its leading degree is exactly e and its leading coefficient is nonzero. Taking one per e gives a triangular basis of the polynomials of degree below p^k, which interpolate on all p^k points. Restricting to allowed rows simply removes evaluation requirements.

In characteristic 3 the formal integral is evaluation at μ, because each digit degree is at most one. If μ lies on the subfield line, prescribe zero there and arbitrary values at other points in full-box interpolation; if it does not, use g above to correct. The resulting rank is exactly the number of allowed points less the indicator that μ is among them.

Example: in F_(3^9), an affine F_27-line not meeting either anchor has rank 27 if it omits the midpoint and rank 26 if it contains the midpoint. In an exceptional p≥7 extension, even a flat through the midpoint loses no rank compared with the uncut polynomial box. This generalization uses only the explicit finite-field tensor model of the [characteristic rank calculation](https://github.com/eliottcassidy2000/math/blob/91f7b7f8d273a8babe6b5c81850ba19d85328c22/research/gauss-paley-elliptic-completed-trace-characteristic-rank.md).
