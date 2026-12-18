# A fair-corner clock saturates exactly the endpoint and midpoint rays

For a three-port positive clock of horizon T, choose one corner of its time simplex uniformly. The fair-corner device attains the sharp integrated budget on every two-level cut. What happens on a genuinely three-level ray? Up to an additive frequency shift, write its values as 0<a<b. The projected clock is uniform on 0,A,B where A=Ta and B=Tb. Set
```
F(z)=(1+exp(iAz)+exp(iBz))/3,
J=∫_R −log|F(v)| dv/v² .
```
**Claim.** J≤π min((A+B)/3,(2B−A)/3), with equality if and only if A=B/2. If the three levels collapse to two, equality also holds. Thus the exact simultaneous cut profile of the fair-corner clock does not simply extend to unmarked three-level rays. This is a statement about this clock, not an impossibility for a general correlated law.

Reflect the projected time about B if necessary, so A≤B/2 and its mean is the smaller bound. In the midpoint case, F is the uniform three-tick clock; its two polynomial roots both lie on the unit circle, so the [grid zero-charge formula](https://github.com/eliottcassidy2000/math/blob/4e3680b37ca51a1e85d977939361a7eeaf35cc69/research/weil-positive-artin-clock-diagonal-sharp-integral-budget.md) gives equality. A two-level cut gives a Bernoulli polynomial (possibly reflected) with no interior roots.

If A/B=m/n is rational in lowest terms with 0<m<n, F has grid polynomial (1+u^m+u^n)/3. The product of root moduli is one. If no root lies strictly inside, all must lie on the unit circle, in which case real coefficients and reciprocal conjugation force the monic polynomial to equal its reciprocal. The middle exponent must be n−m, hence m=n/2. All other rational slopes have a strictly positive root charge.

If A/B is irrational, fix a small y>0 so that lengths 1, exp(−Ay), exp(−By) form a nondegenerate triangle. Choose unit phases u,w such that 1+u exp(−Ay)+w exp(−By)=0. The function G(z)=1+u exp(iAz)+w exp(iBz) has a *simple* zero at iy: if the derivative vanished, the last two summands would be collinear. The continuous line t↦(exp(iAt),exp(iBt)) is dense in the two-torus, since the ratio of A to B is irrational (take t in the arithmetic progression giving the first phase exactly and rotate the second by the irrational step). Translates of 3F therefore converge to G along a sequence, uniformly on compact sets. A small disk wholly in the upper half-plane around iy must, by Rouché's theorem, also contain a zero of some translate, giving an actual zero z₀ of F in that half-plane.

To see strictness from a single zero z₀=x+iy₀, divide F by the upper-half-plane Blaschke factor (z−z₀)/(z−conj(z₀)). The quotient is analytic and bounded by one: this is the disk Schwarz lemma after mapping z₀ to 0 (or use the maximum principle). Its boundary modulus still equals |F|. Along the positive imaginary axis, the negative log of the quotient divided by the height tends to E(time)−2y₀/|z₀|². The same Poisson-kernel inequality and monotone limit used in the [multiscale budget](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md) now give
```
J/π ≤ (A+B)/3 − 2y₀/|z₀|² < (A+B)/3.
```
This closes the irrational case. Independent repeats of the same or different positive corner durations add their integrated budgets, and each nonzero-duration step loses strictly on the same non-midpoint three-level ray.

## Archive tests

- [Exact two-level cut region](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/positive-simplex-clock-exact-cut-budgets.md): keep the number of actual levels in the projected alphabet; the optimal cut construction need not preserve a third phase.
- [Common sum mark and reflected slack](https://github.com/eliottcassidy2000/abstract-structures/blob/c740e221b481b402a84f62085d035e72ba6a618f/abstract-concepts/positive-clock-sum-port-and-reflected-slack.md): choose the reflection before taking the zero charge so the bound compares against the smaller available mean.
- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): reflection of the marked middle slot preserves the three-level polynomial only at the midpoint. Retaining the cut support without that mark cannot detect the defect.

No assertion about Artin zeros, pointwise band optimization, or global arithmetic descent is made.
