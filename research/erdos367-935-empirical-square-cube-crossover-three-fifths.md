# A two-sided empirical square/cube crossover for U=X^a, a<3/5

Fix distinct integer offsets (in particular a fixed consecutive window). Let P and V be their sitewise square- and cubic-powerful products, and write S=P/V for the exact-square register. For any fixed c>0 and **0<a<3/5**, put U=X^a. Then for starts in [X,2X],

    d_X(P≥cU, V≥U) / d_Haar(P≥cU, V≥U) → 1.

This extends the direct use of the full square-vector comparison (which gives the range a<1/2). The [fixed-square-bank lower bound](https://github.com/eliottcassidy2000/math/blob/84f3ac4ad6767921abc47f901ea6b00ef08365c2/research/erdos367-935-smooth-cube-fixed-square-bank-empirical-crossover.md) remains stronger on the lower side, giving the full liminf floor through a=3/4. The improvement here is a matching upper bound through the strict exponent 3/5 range. This is not an individual-window bound.

## Tightness of exact-square primes under the empirical cubic tail

Let B exceed the offset diameter, and let M_B count primes p>B occurring to **exact** valuation two at some named site. We show that for fixed a<3/5,

    limsup_X d_X(V≥U, M_B>0) / d_Haar(V≥U) ≪ 1/B.

Use two cutoffs, R for the product of cubic divisor roots and Z for the exact-square prime. Choose a small fixed δ>0 and set R=X^(a/3+δ), Z=X^(2a/3+δ). Excluding primes p>Z costs density O(1/Z+X^(−1/2)): for each named site sum the counts of multiples of p² up to p≤sqrt(2X+O(1)). This is o(d_Haar(V≥U)), since the latter is a positive constant times U^(−2/3)(log U)^(k−1).

For B<p≤Z and a named site i let L_(p,i) be the exact valuation-two label. Sum the probabilities of {V≥U}∩L_(p,i) as an upper bound on the union. Apply the [cubic divisor inversion and first-crossing bound](https://github.com/eliottcassidy2000/math/blob/8636b4e617feb659bc69c036740fb369f80d141b/research/gauss-erdos-higher-powerful-and-smooth-window-box-rates.md) to the bounded cubic-vector test 1{V≥U}, retaining inversion tuples with root product at most R.

* **Retained terms.** At p>B, if any cubic divisibility mark involves p, its intersection with L_(p,i) is empty: at site i valuation two forbids it and at other sites the offsets are distinct modulo p. Otherwise L_(p,i) is the difference of the p² and p³ divisibility labels, with p coprime to the divisor tuple. Each intersection has CRT discrepancy O(1/X), uniform in p, even when the modulus exceeds X. The absolute inversion coefficients over root products ≤R sum to O(R^(1+ε)). Hence total retained discrepancy over these labels is O(Z R^(1+ε)/X).

* **Omitted empirical terms.** The absolute error per start is O(X^ε) and vanishes unless the actual product of cubic roots exceeds R, by the divisor bound in the same inversion argument. The number of exact-square labels at any start is O(log X), since every label names a prime dividing one of a fixed number of integers of size O(X). Thus summing over labels multiplies the omitted bound by at most O(log X), not Z. The first-crossing bound on the exceptional starts is O(R^(−2+ε)+R^(2+ε)/X+X^(−2/3)). To recall the bound at arbitrary R, first remove a cubic prime q>R by the sum of q³-divisibility counts. Otherwise a product exceeding R has a marked divisor product between R and R²; count that range by CRT and the divisor bound.

* **Omitted Haar terms.** For compatible labels the factor p^(−2)−p^(−3) is independent of the cubic divisor tuple, and incompatible terms are zero. The sum over p>B of the absolute Haar omission is therefore O(R^(−2+ε)/B), by the usual weighted root-product estimate.

Every displayed discrepancy is o(d_Haar(V≥U)) with small enough δ and ε. The controlling retained inequality is ZR/X = X^(a−1+2δ), which needs a−1<−2a/3, precisely a<3/5. The omitted empirical term R²/X has the weaker restriction a<3/4.

In Haar, conditional on L_(p,i) the entire cubic layer at that prime is absent. The other primes retain their independent original coordinates. Removing a nonnegative multiplicative factor can only lower V, so d_Haar(V≥U, L_(p,i))≤(p^(−2)−p^(−3))d_Haar(V≥U). Summing gives O(1/B) relative to the cubic tail. This completes the empirical tightness bound. Using a mere p²-divisibility label in this last step would be wrong: it would include cubic atoms reweighted by the tail.

## Release the fixed bank

For fixed B, S_B only uses a congruence label modulo ∏_(p≤B)p³. The full cubic-vector finite-box bound with that fixed label transfers the joint proxy event {V≥U, S_B V≥cU} in the larger range a<3/4. Its Haar ratio to the cubic tail tends to E_*[min(1,(S_B/c)^(2/3))] by the [marked crossover law](https://github.com/eliottcassidy2000/math/blob/1a950b752694f34610cee0dab7b037bbc303720b/research/riemann-erdos367-935-square-cube-critical-crossover.md). On starts with M_B=0 the proxy and the full mixed event coincide exactly. The tightness result bounds their empirical difference by an (O(1/B)) fraction in the limsup, while the Haar expectations converge to the [all-width crossover](https://github.com/eliottcassidy2000/math/blob/32adc7a2d3c4718bf201f9b14ac7d2fefde05ad8/research/erdos367-935-square-cube-all-width-crossover-breakpoints.md) by monotone convergence. Take X→∞ first and then B→∞. The normalization is positive. The method does not cover a=3/5 because the retained error no longer has a strict power saving there.
