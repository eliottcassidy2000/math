# The balanced local square-test clock has sharp moderate-excursion tails

[Gauss's Brownian clock](https://github.com/eliottcassidy2000/math/blob/e12d1fa299f8872b3a994a34e0bc37e8de851bc3/research/gauss-fermat-local-square-test-brownian-variance-clock.md) gives a path limit at typical scale. For [Shannon's balanced windows](https://github.com/eliottcassidy2000/math/blob/cb7163e9a5ba80bc54a46ba18b237fedc9a3b128/research/shannon-fermat-square-window-gaussian-balanced-digits.md), the digit variance is deterministic. This yields matching exponential rates even for excursions diverging on Brownian scale.

Fix the odd test prime p and the balanced window length `(p^K−1)/2`. Let D_j be the centered digit-revelation increments, M_l their partial sums, and V_l the deterministic sum of their conditional variances through l (V=V_K, of order K). Let b=b_K→∞ with b=o(√V). Then for any fixed h>0,
```
lim b^(-2) log Pr(M_K ≥ h b√V) = −h²/2,
lim b^(-2) log Pr(max_(l≤K) M_l ≥ h b√V) = −h²/2.
```
The same holds for negative excursions. The endpoint can be the centered full local pass count: its unresolved terminal part is bounded by one. The proofs and rates are uniform in the starting rung within the balanced Haar model, not claims about the actual Fermat numbers.

## A controlled likelihood change on the marked clock

Write v_j=Var(D_j | previous digits). The bounded increment and deterministic v_j imply, for all sufficiently small real θ,
```
a_j(θ)=log E[e^(θ D_j) | previous digits]
      = θ² v_j/2 + O_p(|θ|³ v_j).
```
Indeed the conditional third absolute moment is bounded by a fixed multiple of v_j; expand the exponential and logarithm. Differentiating the conditional log moment gives `a'_j(θ)=θ v_j+O_p(θ² v_j)` and `a''_j(θ)≤C_p v_j`, by the same estimates for the tilted first and second moments. These are pathwise uniform statements; only the leading variance is assumed deterministic.

The compensator `exp(θ M_l−sum_(j≤l) a_j(θ))` is a mean-one martingale. For θ=h b/√V, stop at the first upper crossing and use the deterministic upper bound `sum a_j≤θ²V/2+O_p(θ³V)` through every time (for each term use the positive bound with v_j). The crossing probability is at most `exp(−h² b²/2+O_p(b³/√V))`.

For the lower bound fix ε>0 and use θ=(h+ε)b/√V. Define the new law by the terminal compensator. On each step its conditional mean is a'_j, its conditional variance at most C_p v_j. Thus under this law the total drift is `(h+ε)b√V+O_p(b²)` on every path; the residual martingale has total variance O_p(V). Chebyshev gives probability tending to one for the band [h b√V,(h+2ε)b√V]. On this band the density of the original law relative to the new law is at least
```
exp(b²[−(h+ε)(h+2ε)+(h+ε)²/2+o(1)]).
```
Let ε decrease after taking the limit. The endpoint event is included in the maximal event, so these two bounds prove both rates. Apply the same proof to −D_j for the lower rail.

This is a transfer of the [marked holding-clock](https://github.com/eliottcassidy2000/math/blob/dc9b95b06ee2efb1b3002302fb0ac415fe1aa813/research/cauchy-gilbreath-marked-gap-exact-dyadic-holding-clock.md) principle: run the bound on the revealed conditional variance, not just the elapsed number of digits. The deterministic leading term lets the likelihood change work up to a diverging threshold. In the irregular-digit case a typical bracket bound alone does not certify these rarer excursions; exponential control of bracket errors would be needed.
