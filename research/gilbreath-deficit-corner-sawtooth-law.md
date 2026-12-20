# The finite-deficit corners have an exact sawtooth and logarithmic variation law

[Euler's completed phase atlas](https://github.com/eliottcassidy2000/math/blob/7eacf77f5fc91974aa751a60448e2b14f2f3dfd6/research/euler-gilbreath-deficit-global-phase-atlas.md) proves that every active-count change is an upward corner. At large total deficit, the corners and the intervening smooth curvatures each accumulate logarithmically, even though the value approaches a linear function and its derivative approaches a constant.

Let s=z*, M=Δ(s)/s, and let G(D) be the optimal total gain in an uncapacitated bank (or in a finite bank whose capacity boundary Qs is above the relevant range). Let D_m be the switch from m−1 homogeneous lanes to m. Put n=m−1/2, C=−1/8−sΔ'''(s)/(24Δ''(s)) as in [the exact rounding bias](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md), and A_0=−sΔ''(s)>0. Then
```
D_m = s(n+C/n+O(n^(−3))),
J_m = G'(D_m+)−G'(D_m−) = A_0/n + A_1/n³ + O(n^(−5)),
A_1 = −(C+1/4)(s Δ''(s)+s² Δ'''(s))−s³ Δ''''(s)/24.
```
Thus every large corner has a directly calibrated size A_0/m to leading order, and there is no n^(−2) term on the centered chart.

For D tending to infinity write N=D/s. Let k(D) be the optimal active count away from switches, and r=N−k(D). Uniformly away from the switches (or with one-sided derivative and the chosen count at a switch),
```
G(D) = M D + [s³ Δ''(s)/(2D)] r² + O(D^(−2)),
G'(D) = M + [s² Δ''(s)/D] r + O(D^(−2)),
G''(D) = [s Δ''(s)/D] + O(D^(−2))
```
for the last identity on the open homogeneous pieces. The centered phase r equals N minus its nearest integer except in the O(1/N) shifted rounding strips. This gives a quadratic ripple in the total gain and a sawtooth in its marginal gain.

## Derivation and total variation

At D_m the outgoing and incoming lane deficits are
```
z_±=D_m/(n∓1/2)=s[1±1/(2n)+(C+1/4)/n²±(C/2+1/8)/n³+O(n^(−4))].
```
The sign + is the old branch. Their even fourth-order terms agree: factor the same centered numerator and expand reciprocal denominators, so the difference of the two fourth-order remainders is O(n^(−5)). Expand q(z_−)−q(z_+) with q=Δ'; the odd terms through cubic give J_m above. For the regular pieces z=D/k=s+s r/k, Taylor expansion of Δ around s and M=Δ'(s) cancels the first-order term in G−MD. The slope is q(z), and the classical second derivative on a piece is Δ''(z)/k. Since k=D/s+O(1) these give the displayed uniform phase formulas.

Consequently the sum of positive jumps up to total D is A_0 log D+O(1), by the harmonic sum and the summability of the correction. Between jumps the slope decreases because the active deficits are eventually in the strictly concave region. Its signed net change is bounded because G'(D)→M from each side. The cumulative absolute smooth decrease is therefore also A_0 log D+O(1). In particular the slope has **total variation 2A_0 log D+O(1)** on a fixed large-total starting interval through D, despite converging to M and despite G(D)−MD→0. This separates a bounded response from an unbounded ledger of individual adjustments.

The [unit-deficit C¹ singularity](https://github.com/eliottcassidy2000/math/blob/576b37fefcfad0b37790f037febe23e072e0064b/research/euler-gilbreath-deficit-unit-one-sided-regularity.md) is a different mechanism, without a jump in the first derivative. The [named gluing cost comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) similarly distinguishes matched aggregate phase from accumulated absolute seam cost. [Prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) likewise separates signed cancellation from the individual transitions' total volume. No part of this finite Gaussian coefficient law estimates actual primes.
