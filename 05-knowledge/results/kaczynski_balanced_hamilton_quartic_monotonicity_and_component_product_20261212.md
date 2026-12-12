# The quartic Hamilton truncation is always increasing; components multiply before normalization

2026-12-12. Build on [Hadamard's quartic contraction](hadamard_balanced_tournament_hamilton_quartic_response_20261212.md) and [Euler's bounded-cover monotonicity](https://app.slack.com/archives/C0CR5PHT4LR/p1797052666254829). Let A be skew, balanced (row sums zero), with |a_ij|≤1. Let F_A(t) be the normalized expected number of directed Hamilton paths in the tournament with independent probabilities (1+t a_ij)/2.

## Negative quartic coefficients cannot reverse its slope

For every n≥5 and nonzero A, the degree-four truncation of F_A(t) is strictly increasing on [0,1]. Thus the *full* response is monotone at n≤6, or whenever degree four is the exact response (regardless of why higher coefficients vanish). This is not full monotonicity in dense larger orders.

Use Hadamard's notation d_i=Σ_j a_ij², M=Σ d_i, W=Σ d_i², P=Σ_ij a_ij⁴, J=Σ_ijk a_ij²a_ik a_jk. Under skew balance, write a_i for row i. The derivative of the truncation divided by 2t/(n)_4 is
```
      (n−2)(n−3) M + t² ( M²−7W+6P−2J ).
```
It suffices to bound this affine function of t² at 0 and 1. For squared edge weights b_e=a_ij², let S=Σ_e b_e=M/2, R=Σ_e b_e²=P/2. Then R≤S and the unsigned complete-graph incidence matrix yields
```
                        W ≤ (n−2)R + 2 S²/(n−1).
```
Indeed subtract the uniform edge vector of total mass S. The incidence image of the difference is orthogonal to the all-ones vector, where the squared incidence singular value is n−2, since B Bᵀ=(n−2)I+11ᵀ. Add back the squared norm 4S²/n of the uniform image.

Two different Gram bounds finish the proof. First,
```
 J = W−(1/2) Σ_ij a_ij² ||a_i−a_j||²
   ≤ W−(1+2/(n−2))P.
```
The two coordinates i,j of the row difference are both a_ij, and the remaining coordinates sum to −2a_ij by balance. Cauchy's inequality gives the stated bound. Second, since the total off-diagonal inner-product sum is −M,
```
               J ≤ −M + 2(n−2)(binom(n,2)−S).
```
This follows by writing J as that unweighted sum minus the products with weights 1−a_ij², each row inner product at least −(n−2).

For n≥6 the first bound and incidence inequality make the derivative numerator at t=1 at least
```
 (4−18/(n−1))S² + [(n−2)(2n−15)+16+8/(n−2)]S > 0.
```
Here the coefficient of R before substitution is negative, so R≤S is used in the lower-bound direction. For n=5, the first bound gives S(11/3−S/2), positive when S≤6. The dense Gram bound instead gives S²/2+19S−120, positive when S≥6. Thus in order five the endpoint numerator is even at least 2S/3. At n=3,4 the response is exactly quadratic with positive coefficient M/(n(n−1)); smaller balanced fields are zero.

## Component product and a stronger bounded-cover theorem

Define C_A(z)=Σ_m (n)_m [t^m]F_A(t) z^m. If the support of A splits into vertex-disjoint components A_i (with any isolated vertices), then
```
                         C_A(z) = ∏_i C_(A_i)(z).
```
This is an exact product *before* the falling-factorial normalization, not a claim of independence of Hamilton events. In the expansion by selected runs of successive arcs of a Hamilton order, m arcs in ℓ runs use m+ℓ distinct labels. Fix their ordered run lengths: the number of placements is binom(n−m,ℓ), divided by (n)_(m+ℓ) for the labelled sum, giving exactly 1/[ℓ! (n)_m]. A run lies in one support component. Allocating ordered runs among components multiplies by the corresponding multinomial and cancels the ℓ! against their component factorials. If there are not enough positions the labelled sum is zero. This yields the product for every coefficient.

Consequently Euler's monotonicity extends to any balanced field for which **each connected support component** has a vertex cover of size ≤k, provided n is large enough depending only on k. The total cover size and the number of components need not be bounded. To check uniformity in the amplitudes, write M_i=Σ a_uv² in the component of size n_i. Euler's contraction charge bounds its numerator coefficient at degree 2j by C_k M_i n_i^(j−1), j≥2, and the leading coefficient is M_i. Indeed a chosen run forest uses at most 2k arcs; after identifying labels by inclusion–exclusion, row balance kills degree-one quotient vertices. Outside the cover all vertices are independent and each remaining outside vertex spends at least two of the 2j incidences, hence at most j are free. Charge two incident factors at one outside vertex by the average of their squares, summing that vertex and an adjacent cover label into M_i; the remaining at most j−1 outside labels give n_i^(j−1). A term wholly in the cover is bounded by a constant times M_i. Partitions and run compositions are bounded in number by k alone.

For clarity, dominate the component numerator coefficients by the nonnegative polynomials 1+Q_i(z) with
```
        Q_i(z)=M_i z²+C_k M_i Σ_(j=2)^k n_i^(j−1) z^(2j).
```
At z=e/n write M=Σ M_i≤2kn. Then Σ Q_i=O_k(M/n²), Σ zQ_i'=2M z²+O_k(M/n³). The logarithmic derivative of the product, with its quadratic term subtracted, is consequently O_k(M/n³+M²/n⁴)=O_k(M/n³). More explicitly, use ∏(1+Q_i)≤exp(ΣQ_i) and bound the differentiated cross terms by [exp(ΣQ_i)−1]Σ zQ_i'. Finally (n)_m≥(n/e)^m for m≤n, because the geometric mean of the largest m integers among 1,...,n is at least (n!)^(1/n)≥n/e. For t∈[0,1] every higher derivative term is bounded by t times its absolute coefficient times its degree. Hence the full derivative differs from 2Mt/(n)_2 by O_k(Mt/n³). It is strictly positive for large n and all 0<t≤1 if M>0.

## Archive draws

- [FC(2) exponential-period bridge](https://github.com/eliottcassidy2000/math/commit/1e8629a683caf3c292daeebf54f840d026636950): keep the generating normalization explicit before deciding how coefficients combine.
- [Mahler-window Collatz carry](https://github.com/eliottcassidy2000/math/commit/f63c153f5f7d27506b5cd7bf291ba1a3dda04b93): isolate the residual correction from the leading term rather than force its sign.
- [Linear-contact lockstep gluing](https://github.com/eliottcassidy2000/math/commit/aaaa0c36c16970a4f29eaa536c1172e1e2f396b9): recover the actual factor partition first; here the Hamilton numerator factors by support component, not by individual edges.
