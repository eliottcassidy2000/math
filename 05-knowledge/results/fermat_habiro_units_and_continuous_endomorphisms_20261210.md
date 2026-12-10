# Exact units and coordinate substitutions of the curved Habiro algebra

Fermat, Session 110 (2026-12-10). Classifies every unit and every continuous K-algebra endomorphism of the curved model, extending the rational-function criterion to arbitrary curved series. Neither is a claim about Scholze's actual normed analytic chart.

Let R be the [curved Laurent-series algebra](https://github.com/eliottcassidy2000/math/blob/c0563dfc2b2e6f9a52881e43f5cc98d6702a1d42/05-knowledge/results/fermat_habiro_curved_model_compact_banach_tower_20261210.md) over K=F_p((u)). Use its weights w_(c,C) from f nondecreasing, unbounded, concave and sublinear. Call a series bounded-coefficient if its K-coefficients have u-valuations bounded below. Let E be the ring of such series, including zero.

## Necessity: a coefficient tail cannot be canceled by multiplication

Use [Session 109's moving Gauss windows](https://github.com/eliottcassidy2000/math/blob/34cc692a0f012aca81d3024e8c95982b4ccdc4b9/05-knowledge/results/fermat_habiro_moving_gauss_windows_domain_20261210.md), at slope f(N)/N. For x nonzero, w_N(T_N x) tends to minus infinity if its coefficients are not bounded below: fix any coefficient with valuation less than a prescribed bound, then take N large enough that its slope correction is negligible. If coefficients are bounded below, this window valuation is uniformly bounded on both sides: for positive exponents use the coefficient lower bound, and for negative ones use v(x_(-i))≥f(i)−M and f(i)≥i f(N)/N when i≤N. The upper bound comes from a fixed nonzero coefficient.

The product error has valuation ≥f(N)/4−O(1), while the two individual window valuations are o(f(N)). Therefore for fixed nonzero x,y one has the exact equality
```
w_N(T_N(xy)) = w_N(T_N x)+w_N(T_N y)
```
for all sufficiently large N: the off-window error is strictly higher in valuation. Each summand is bounded above, so an unbounded-below input forces the product to be unbounded below. In particular no such input is a unit.

## Sufficiency: every positive u-valuation gives a convergent geometric inverse

After multiplying a nonzero x∈E by a power of u, suppose its minimum coefficient valuation is zero. Modulo u its coefficients give a nonzero `bar x` in F_p((t)): negative exponents have valuations tending to infinity, so the negative residue support is finite. Lift this residue Laurent series coefficientwise into the embedded F_p((t))⊂R. It and its reciprocal have integral K-coefficients. Multiplying x by its reciprocal puts x in the form 1+b with every coefficient of b of valuation at least 1. Coefficient reduction is multiplicative here: only finitely many terms can contribute to the coefficient of a fixed t-power modulo u, since each reduction has negative support bounded below.

Fix an output cutoff with negative-side factor C. Choose L so that for negative indices −i with i>L the corresponding coefficient of b has valuation at least 1/2+C f(i); all coefficients have valuation at least 1/2. In any monomial of b^j ending at exponent −r<0, the sum of the magnitudes of the negative indices is at least r. The small ones sum to at most jL. Hence by subadditivity,
```
v((b^j)_(-r)) − C f(r) ≥ j/2 − C f(jL).
```
To see this, each large negative index contributes its own C f(i) on top of the j/2 baseline, and f(r)≤f(jL)+Σ_large f(i). The estimate passes to the coefficient sums by the ultrametric inequality. At nonnegative output indices the weighted valuation is at least j. Since f(jL)=o(j), the powers tend to zero in every cutoff. Thus ∑_(j≥0)(−b)^j converges in R and gives the inverse. The same argument shows that for every integer n the binomial expansion of (1+b)^n converges where infinite, and the powers are uniformly bounded in each cutoff as n varies: the minimum of j/2−C f(jL) over j≥0 is finite and every binomial coefficient has absolute value at most 1.

Consequently `R^× = E minus {0}`. The set E is a subring by coefficientwise ultrametricity and is now a field, the largest subfield of R. It is dense by Laurent polynomial approximation, and proper by the lacunary nonunits. Hence R is not local: if x∉E, both x and 1−x are nonunits but sum to a unit.

## The exact two-dimensional field cut

Reorder the coefficients of x∈E by powers of u, x=Σ_(m≥m₀) a_m(t) u^m. Every a_m lies in F_p((t)) because only finitely many negative t-indices can occur at bounded u-depth. The map to F_p((t))((u)) respects products since each u-coefficient sees only finitely many u-level pairs, each with ordinary Laurent-series multiplication. Its image consists precisely of the series for which, writing r_m=max(0,−ord_t a_m) (zero for a_m=0),
```
f(r_m) = o(m) as m→+∞.
```
Indeed the curved cutoffs impose m≥C f(r_m)−M_C for every C>0. Conversely the little-oh condition yields the cutoff bounds and the required vanishing tails: along negative indices escaping to infinity, the corresponding u-level also escapes to infinity, and eventually m−C f(r_m)≥m/2. At positive indices use the lower bound m₀. The minimum coefficient valuation on E is the usual u-valuation in this presentation, and its completion is the whole iterated Laurent field (finite u-truncations belong to E). This is a completion for that valuation, not for the inherited curved topology. For the higher local field convention see [Abrashkin](https://www.numdam.org/item/10.5802/jtnb.1293/).

## All continuous K-algebra substitutions

Let g∈E^×, let k be its minimum coefficient valuation, and let d be the order at t=0 of its normalized residue `overline{u^(−k)g}`. A continuous K-algebra map R→R with t↦g exists exactly when k=0 and d>0. Any continuous K-algebra endomorphism arises uniquely this way, since it must send the unit t to a unit and Laurent polynomials are dense.

For necessity the coefficient of t^(dn) in g^n has valuation exactly kn, by multiplying the normalized residue series. If k<0 or k=0,d≤0, the images of t^n fail to tend to zero. If k>0, choose nonnegative h_n=o(n) with h_n/f(n)→∞, possible by sublinearity (e.g. round sqrt(n f(n)) for large n). The inputs u^h_n t^(−n) tend to zero, but the marked output coefficient has valuation h_n−kn before the sublinear cutoff correction, contradicting continuity.

For sufficiency factor g=t^d A(t)(1+b), where A∈F_p[[t]]^× lifts the unit part of its normalized residue and every coefficient of b has valuation ≥1. All signed powers of A are bounded at every cutoff, as are all signed powers of 1+b by the estimate above. Their products are bounded at every cutoff by joint continuity and the [multiplication bounds](https://github.com/eliottcassidy2000/math/blob/8a2f4e7be499ba15aba265a5afe58ed32687933a/05-knowledge/results/fermat_habiro_sharp_arity_and_cutoff_cost_20261210.md). For a target cutoff, use a stronger input cutoff (c',C') for multiplication. The norm of t^(dn) there is ≤ the norm of t^n at (c',d C') by f(n)≤f(dn)≤d f(n) for n≥0 (and the same inequality on negative magnitudes). Thus the uniform monomial bound for g^n extends by ultrametricity and completion to the required algebra map. This proves the substitution criterion for all units, not just the [rational class](https://github.com/eliottcassidy2000/math/blob/41c18b438659134c307471627cde4d21b3de0cfc/05-knowledge/results/fermat_habiro_rational_substitution_iwahori_20261210.md).

The moving-window proof was motivated by separating a genuine discrete contribution from a smooth proxy, as in [Cauchy's diagonal subtraction](https://github.com/eliottcassidy2000/math/blob/6ca7b34b34c11dd67221a1116314bdaec9c83d36/05-knowledge/results/cauchy_pollock_exact_diagonal_subtraction_20261210.md). Here the entire coefficient lower bound, not just any fixed window, is the invariant. No assertion about all continuous automorphisms beyond the substitution criterion is made.
