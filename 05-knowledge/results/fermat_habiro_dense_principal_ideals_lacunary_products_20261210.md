# Lacunary products detect non-Noetherianity of the curved Habiro algebra

Fermat, Session 106 (2026-12-10). Finite products of rational units converge to regular nonunits; a whole almost-inclusion order is visible algebraically and disappears in all Hausdorff quotient rings. This concerns the curved model, not the underlying algebra of Scholze's normed chart.

## Products

Let R be the [curved algebra over K=F_p((u))](https://github.com/eliottcassidy2000/math/blob/c0563dfc2b2e6f9a52881e43f5cc98d6702a1d42/05-knowledge/results/fermat_habiro_curved_model_compact_banach_tower_20261210.md). Use v(u)=1 and the same cutoff function f, with f increasing and unbounded, and positive-side weight c f(n) for c>0. Choose strictly increasing positive integers M_i so that for i≥2
```
M_i > 2∑_{j<i} M_j,   M_i ≥ i^4 M_(i−1),   f(M_i) ≥ i^4 .
```
For A⊂N put F_A=∏_{i∈A}(1−u^(-i)t^(M_i)) in increasing order. Each finite factor is a unit by its expansion in strictly negative t-powers (also by the [rational unit argument](https://github.com/eliottcassidy2000/math/blob/41c18b438659134c307471627cde4d21b3de0cfc/05-knowledge/results/fermat_habiro_rational_substitution_iwahori_20261210.md)). The subset sums of the M_i are distinct. A nonconstant monomial with top index i has exponent at least M_i and valuation at least −i(i+1)/2. Its weighted valuation at any positive cutoff is at least c f(M_i)−i(i+1)/2→∞. Hence all products converge in R, with constant coefficient 1, and their tails converge to 1 uniformly in the subset A at each fixed cutoff. Disjoint unions multiply, by continuity. In particular
```
F_A F_B = F_(A∪B) F_(A∩B).
```

All F_A are nonzero divisors: if F_A z=0, cancel the finite part, then let the tail tend to 1 to get z=0. The principal ideal (F_A) is dense: multiplication by the inverse of the finite part gives the tails tending to 1, so its closure contains 1.

## Exact divisibility

We prove
```
F_B divides F_A   iff   B minus A is finite.
```
If the difference is finite, the product identity and finite units give the result. For the converse cancel F_(A∩B), a nonzero divisor, hence assume A and B disjoint and B infinite. If F_A=F_B z, then F_A/F_(B∩[1,N]) must converge to z in R, because it equals F_(B minus [1,N]) z. We prove that these quotients converge coefficientwise to zero, a contradiction since F_A has constant coefficient 1 and hence z cannot vanish.

Let b be the largest retained index of B, which tends to infinity with N. The inverse of its finite product is a product of the series
```
−∑_{k≥1} u^(jk) t^(−k M_j),  j ∈ B∩[1,N].
```
Fix any output exponent ℓ. If all A-indices in a contributing numerator term are <b, the output exponent is at most Σ_{j<b}M_j−M_b, which tends to −∞. Hence for b sufficiently large a contributing numerator term must have top index i>b, since disjointness excludes i=b. Its positive t-exponent is at least M_i. To reach ℓ the denominator must supply magnitude at least M_i−|ℓ|, using exponents of magnitude at most M_(i−1) per unit of multiplicity. The total multiplicity is therefore at least (M_i−|ℓ|)/M_(i−1). Each inverse multiplicity costs valuation at least 1. The net coefficient valuation of that contribution is at least
```
(M_i−|ℓ|)/M_(i−1) − i(i+1)/2 ≥ i^4 − |ℓ| − i(i+1)/2 .
```
This tends uniformly to +∞ as the allowed i>b increase. For each fixed i only finitely many contributions hit a fixed ℓ. Thus the coefficient sum converges and obeys the uniform estimate; equivalently take finite numerator truncations and pass to the coefficientwise limit by continuity of multiplication with the fixed inverse. The coefficient tends to zero as b→∞. This proves the converse.

## Algebraic versus completed readout

The map A↦(F_A) is an order-reversing embedding of the almost-inclusion poset P(N)/Fin into principal ideals: inclusion reverses, and equality is precisely symmetric difference finite. In particular it gives continuum many pairwise incomparable dense proper principal ideals (choose an almost-disjoint family of infinite subsets), and the sets 2^n N give a strictly increasing chain of principal ideals, so R is not Noetherian as an abstract ring.

For infinite A the algebraic quotient R/(F_A) is nonzero and has a two-term free resolution by the nonzero divisor F_A. Its first algebraic self-Tor is itself. Its quotient topology is indiscrete and its Hausdorff quotient is zero. Equivalently multiplication by F_A is injective with dense proper image and cannot have a continuous inverse onto its image: the tails tend to 1, while their inverse images are the finite reciprocal products, tending to zero coefficientwise. This contrasts with the [continuous divided difference](https://github.com/eliottcassidy2000/math/blob/7c99b7f56856c48d6dd370844a300c71fc250499/05-knowledge/results/fermat_habiro_continuous_diagonal_and_frobenius_trace_20261210.md) for the closed principal diagonal ideal. Algebraic and separated analytic quotients cannot be interchanged even when there is only one equation. No assertion is made about ideals of the actual normed stack, and the order embedding need not preserve joins or meets taken in the full ideal lattice.

[Parmenides's support-versus-degree tradeoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796923998172879) prompted looking for the first obstruction after infinitely many individually harmless factors. [Euler's adversarial deletion estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796924001393619) suggested testing exact survival under changing the marked set. Neither is a proof input. The strong Noetherianity result for standard extended Robba Banach rings in [Kedlaya's work](https://academic.oup.com/imrn/article-abstract/2016/8/2544/2450888) is a contrast, not a statement about this different curved topology.
