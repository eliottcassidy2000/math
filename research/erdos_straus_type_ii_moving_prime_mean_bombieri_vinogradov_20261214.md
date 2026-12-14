# The short Type II Haar means transfer to polynomial-size windows over primes

Fix m≥4, 0<θ<1/2 and any A>0. Uniformly for integers K≤X^θ, the average over primes X<p≤2X of the number of Type II witnesses, or separately the number of doubled rows, differs from the corresponding [Haar-unit mean](https://github.com/eliottcassidy2000/math/blob/547dd16fea9a1021d70a25e44fa8b1814ad34f12/research/erdos_straus_type_ii_haar_mean_two_logarithmic_scales_20261214.md) by O_(m,θ,A)((log X)^(-A)). In particular if K→∞ the means have the explicit cubic-log and quadratic-log main coefficients computed there, without taking the two limits separately. This remains a first-moment theorem; it does not assert typical concentration, full-window average asymptotics, or a witness for each prime.

The prime-distribution inputs are the Bombieri–Vinogradov and Brun–Titchmarsh estimates in the form used by [Elsholtz and Tao, Appendix A](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A1AB4837F744ED30E0F1243E65C2B646/S1446788712000468a.pdf/div-class-title-counting-the-number-of-solutions-to-the-erd-s-straus-equation-on-unit-fractions-div.pdf#page=52). Their Theorem 1.1 concerns order of magnitude for the unrestricted Type II count averaged over prime denominators. [Jiang, Theorem 1.2](https://arxiv.org/abs/2609.09204) gives an upper bound for the short window. The result here specifies the constants and separates ordinary from double hits in a window of fixed exponent strictly below 1/2.

## The weighted progression transfer

For q=mY−1 let w_q(a) be either the witness multiplicity (0,1,2) or the indicator that the row is doubled, for a unit class a mod q. Write w_q=sum_a w_q(a). In either case w_q≤τ(Y²). For X large, p≥X>mK², so the positive ordering constraints are automatic; these weights are valid over the whole prime interval and do not depend on where p sits within a class. Moduli q are distinct over rows.

Cut at H=(log X)^B for B chosen in terms of A. For light rows w_q≤H, the unnormalized difference from the logarithmic-integral prediction is bounded by H times the Bombieri–Vinogradov maximum-over-classes sum. All q≤mX^θ are in its range; applying at X and 2X and choosing its log-saving exponent large makes the normalized error O(log^(−A) X).

For heavy rows use Brun–Titchmarsh, which bounds each class's normalized mass by O_θ(1/φ(q)). Thus both the prime and Haar heavy contributions are bounded, up to constants, by
```
sum_(heavy Y) w_q/φ(q) ≤ (1/H) sum_(Y≤K) τ(Y²)²/φ(mY−1).
```
The rightmost sum is O_m(log^10(2K)). Indeed q/φ(q)≪log(2q), from the convergent correction between ∏_(ell|q)(1+1/ell) and q/φ(q). Also τ(Y²)≤d₃(Y) and d₃(Y)²≤d₉(Y): on each prime exponent, two weak three-part compositions can be recovered as the row and column sums of a deterministically chosen nonnegative 3-by-3 integer matrix with those sums. Unique recovery gives the inequality, and multiplying over primes proves it. Finally ∑_(Y≤K) d₉(Y)/Y≤(1+log K)^9. Take B>A+10. Replacing the logarithmic-integral normalization by the prime interval's cardinality costs arbitrarily many inverse logarithms (the modulus-one term), completing the transfer.

The important point is that the modulus **inventory** grows under the distribution theorem, not the joint CRT modulus. The rare high-multiplicity rows are controlled by a divisor moment rather than taking the worst weight across all moduli. No assumption about inter-row correlations enters.
