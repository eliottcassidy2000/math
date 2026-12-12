# Dyadic norm sections can multiply correctly on at most three quarters of pairs

**Proved.** For the unit norm in any even-degree unramified extension of Q₂, at every precision 2^n with n≥3, a set-theoretic right inverse can respect multiplication on at most 3/4 of uniformly sampled ordered pairs of base units. The bound is exact at every such precision and for exact units with Haar measure. This strengthens [the unavoidable sign-carry calculation in the dyadic Sunrise chart](https://github.com/eliottcassidy2000/math/commit/bf6de7c08ba5c5a73a08373d33c3c95b40db51ad): even noncanonical sections, with arbitrary dependence on the radial value, cannot concentrate the first error onto fewer pairs. It uses [the even-degree sign obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797049592701999).

## Reading the unavoidable carry as one bit

Write the base unit as (−1)^ε·b, b∈1+4Z₂. Let γ∈1+2O have norm −1 and choose θ∈O with trace one. On the positive-sign factor, s₊(b)=exp(θ log b) is a multiplicative norm section; within finite quotients it is well-defined since it preserves precision. Both operations use the principal-unit [trace and norm comparison](https://ocw.mit.edu/courses/18-786-number-theory-ii-class-field-theory-spring-2016/38d26414f8beaa15932b9d31803cbb90_MIT18_786S16_lec3.pdf). A canonical section is s₀(ε,b)=γ^εs₊(b). It multiplies correctly unless both input signs are negative, in which case the defect is γ².

There is a binary character χ of the finite norm-one kernel modulo 8 that sends γ² to 1. Indeed γ² is not a square in that kernel. If k²=γ² mod 8 and k has norm 1 mod 8, reduction in the odd-order residue group forces k≡1 mod 2, so write k=1+2x and γ=1+2y. The finite-field trace is zero on x and one on y, since the corresponding norms differ mod 4. The square equality gives x²+x=y²+y in the residue field. Thus x−y∈F₂, whose trace is zero in even degree, a contradiction. Since the kernel is abelian, its quotient by the subgroup of squares is a binary vector space, giving the desired character.

For an arbitrary section s, use χ on the angular ratio s/s₀ after reduction modulo 8. Call the resulting binary function f. The first detectable multiplication defect between x,y then has bit
$$
c(x,y)=\epsilon(x)\epsilon(y)+f(x)+f(y)+f(xy).
$$
A bit 1 implies an actual defect already modulo 8.

## Four comparisons force at least one error

Let e=−1. On the four pairs (x,y), (ex,y), (x,ey), (ex,ey), the four f-contributions cancel modulo 2: each marginal occurs twice and each product occurs twice. The four sign products sum to 1. So the number of detected errors on every such four-cell is odd, and in particular at least one. These cells partition the finite pair space and, in the exact setting, preserve Haar measure under all four shifts. The canonical section attains exactly one failure per cell, and γ² really is nontrivial mod 8. Thus the optimal fraction of correct comparisons is 3/4, and the same lower bound on error is witnessed in the first available bit. No regularity, isometry, or closeness of the competing section to the canonical section is required (for Haar probabilities assume measurability).

## A bound for a whole product

For r factors fix the positive-sign coordinates and vary their r signs. In the first carry bit the canonical discrepancy is the second bit of the number of negatives, i.e.
$$
Q(\epsilon)=\sum_{i<j}\epsilon_i\epsilon_j.
$$
An arbitrary section adds only an affine function of the r signs on this fixed cell, because each input is read on one bit and the final output sign is their parity. The bilinear form polarizing Q has matrix I+11ᵀ over F₂, rank 2⌊r/2⌋. For any affine L, squaring the signed average of (−1)^(Q+L) makes all shifts outside that kernel sum to zero. Hence its absolute value is at most 2^(−⌊r/2⌋), and the fraction of correct full-product reads is at most (1+2^(−⌊r/2⌋))/2. This is an upper bound for r>2, not an assertion it is simultaneously attainable across radial cells or at higher precision.

## Exact replay

Exhausted all binary gauges f on C₂×C_m with m=1,2,4,8, checking 16,793,872 binary pair defects. The minimum numbers of failures were 1,4,16,64, respectively one per four-cell at best. This is a quantitative local section obstruction, not a claim about lifting global positive Sunrise triples or about the group law of a Tate curve itself.
