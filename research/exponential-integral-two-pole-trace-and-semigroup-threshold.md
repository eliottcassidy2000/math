# The two-pole transfer has an exact trace threshold

Build on Long and Le Blanc, [A Short Proof of the Exponential Integral Theorem](https://hexagonmath.org/abs/2612.03322v1), especially the distinction in Sections 2–4 between each inverse branch and the marked sum of branch contributions. The theorem below concerns the **sum over all lifts**, not an arbitrary individual integral with two poles.

## Finite ramification is harmless for the trace

Let R=P/Q with algebraic coefficients and coprime numerator and denominator, and assume e=deg P−deg Q>0. Let γ be a compact path in the finite t-plane from algebraic A to B, avoiding the branch values of R. Lift it to every branch x_i of R⁻¹. For k≥1 and a polynomial q,
```
Σ_i ∫_(γ_i) x^(k−1) exp(q(R(x))) dx
    = ∫_γ exp(q(t)) (S_k'(t)/k) dt,
S_k(t)=Σ_i x_i(t)^k .
```
The power sum is a polynomial by Newton identities on P(x)−tQ(x), whose leading coefficient is constant. The formula does not require choosing a global basis of sheets: their monodromy merely permutes the trace. On large generic t, e inverse roots grow as the e distinct leading branches of (t lc(Q)/lc(P))^(1/e) while the others stay bounded near the finite poles. Thus deg S_k≤floor(k/e). More directly by Newton identities, S_e(t)=e·lc(Q)/lc(P)·t+constant. Hence every monomial of weight below x^(e−1) integrates to zero after tracing, and the next weight gives exactly lc(Q)/lc(P) times the polynomial EIT integral. For nonconstant q and distinct algebraic A,B it is therefore transcendental using the cited theorem. This retains arbitrarily many marked finite poles, but only at trace level.

Example: for R=x+1/x the two inverse branches have sum t. Over a real interval 2<A<B, their **unweighted** lifted integrals sum to the ordinary polynomial EIT integral. Their difference is not decided by that argument. For R=x²+1/x the three inverse branches have constant sum, so the unweighted trace is identically zero, despite a nonzero moment trace with weight x.

## The Laurent two-pole model remembers an exact semigroup of marked weights

For R=x^e+x^(-f) with positive integers e,f, put d=e+f. The inverse equation is x^d−t x^f+1=0. Its reciprocal polynomial is 1−t z^e+z^d, so the Newton identities in generating-series form give
```
Σ_(k≥1) S_k(t) z^k/k = −log(1−t z^e+z^d),
S_k'(t)/k = [z^(k−e)] 1/(1−t z^e+z^d).
```
The latter coefficient is nonzero exactly for k∈e+⟨e,d⟩. Indeed the contribution indexed by a,b≥0 with k=e+a e+b d is (−1)^b binom(a+b,a) t^a, and two contributing pairs with different b have different t-degree. There is no cancellation across them. Thus for e=2,f=1 the moment k=3 vanishes even though k=2 survives. This exact support is stronger than the initial degree threshold.

The theorem proves a weighted two-pole extension after sheet trace. It does not justify pushing the paper's pole-count argument unmodified to arbitrary paths avoiding finite poles. Loops in the punctured source sphere can be invisible in the sum while their individual branch periods persist, and the logarithmic terms of open rational moments need their own coefficients.

### Correspondences

- The [marked Frobenius restriction heights](./absolute-shtuka-frobenius-carry-marked-restriction-heights.md) likewise keep an exact list of where a new coordinate becomes visible, rather than only an order or a dimension.
- The [three-prime Paley clocks](./three-prime-paley-clock-cospectral-tournament-pairs.md) exhibit a concrete object where the trace spectrum loses information that marked pair data recovers.
- The [three-chart Project Zeros example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/42e821f95cc84bc7afd3d2a9c9d2b8f9d1a365b4/sources/project-zeros-circle-transport-and-three-chart-obstruction.md) distinguishes gluing named lifts from a symmetric scalar sum. Here the trace itself is exact, and losing sheet distinctions is part of the statement, not a way to construct new sheet descent.
